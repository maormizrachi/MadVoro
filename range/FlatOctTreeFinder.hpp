#ifndef MADVORO_FLAT_OCT_TREE_FINDER_HPP
#define MADVORO_FLAT_OCT_TREE_FINDER_HPP

#include "finders/RangeFinder.hpp"
#include <spatial_ds/SpatialDsError.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>
#include <unordered_set>
#include <vector>

namespace MadVoro
{
    // Dense bitset over local owned point indices [0, NumBits), used for self-ignore
    // and per-rank sent-point tracking.
    class DensePointBitset
    {
    public:
        DensePointBitset() = default;

        explicit DensePointBitset(std::size_t NumBits)
        {
            Reset(NumBits);
        }

        inline void Reset(std::size_t NumBits)
        {
            NumBits_ = NumBits;
            Words_.assign((NumBits + 63u) >> 6u, std::uint64_t{0});
        }

        inline void EnsureCapacity(std::size_t MinBits)
        {
            if(MinBits > NumBits_)
            {
                NumBits_ = MinBits;
                Words_.resize((MinBits + 63u) >> 6u, std::uint64_t{0});
            }
        }

        inline void Clear()
        {
            std::fill(Words_.begin(), Words_.end(), std::uint64_t{0});
        }

        inline std::size_t Size() const noexcept
        {
            return NumBits_;
        }

        inline bool Test(std::size_t Index) const noexcept
        {
            if(Index >= NumBits_)
            {
                return false;
            }
            return ((Words_[Index >> 6u] >> (Index & 63u)) & std::uint64_t{1}) != 0u;
        }

        inline void Set(std::size_t Index) noexcept
        {
            if(Index < NumBits_)
            {
                Words_[Index >> 6u] |= (std::uint64_t{1} << (Index & 63u));
            }
        }

        // Sets Index and returns true iff Index was not previously set.
        inline bool Insert(std::size_t Index) noexcept
        {
            if(Index >= NumBits_)
            {
                return false;
            }
            const std::size_t Word = Index >> 6u;
            const std::uint64_t Mask = std::uint64_t{1} << (Index & 63u);
            if((Words_[Word] & Mask) != 0u)
            {
                return false;
            }
            Words_[Word] |= Mask;
            return true;
        }

    private:
        std::size_t NumBits_ = 0;
        std::vector<std::uint64_t> Words_;
    };

    // Contiguous 80-byte-node octree matching OctTree<IndexedVector<PointT>> / OctTreeFinder<PointT>
    // subdivision, near-duplicate handling (1e-12), sphere-box tolerances, DFS visit order, and
    // closestPointDistance bit-for-bit, with a depth/zero-shrink overflow bucket guard for robustness.
    template <typename PointT>
    class FlatOctTreeFinder : public RangeFinder<PointT>
    {
    public:
        using coord_type = typename PointT::coord_type;

        static constexpr std::int32_t kEmptyChild = std::numeric_limits<std::int32_t>::min();
        static constexpr int kMaxDepth = 64;

        struct FlatOctNode
        {
            coord_type Min[3];
            coord_type Max[3];
            std::int32_t Child[8];
        };

        static_assert(!std::is_same<coord_type, double>::value || sizeof(FlatOctNode) == 80,
                      "FlatOctNode must be 80 bytes for double coordinates");

        FlatOctTreeFinder(const std::vector<PointT> &Points, const PointT &LL, const PointT &UR)
        {
            Build(Points, LL, UR);
        }

        template <typename RandomAccessIterator>
        FlatOctTreeFinder(RandomAccessIterator First, RandomAccessIterator Last,
                          const PointT &LL, const PointT &UR)
        {
            std::vector<PointT> Copy(First, Last);
            Build(Copy, LL, UR);
        }

        FlatOctTreeFinder(const FlatOctTreeFinder &) = default;
        FlatOctTreeFinder &operator=(const FlatOctTreeFinder &) = default;
        FlatOctTreeFinder(FlatOctTreeFinder &&) noexcept = default;
        FlatOctTreeFinder &operator=(FlatOctTreeFinder &&) noexcept = default;
        ~FlatOctTreeFinder() override = default;

        inline std::size_t size() const override
        {
            return TreeSize_;
        }

        inline const PointT &getPoint(std::size_t Index) const override
        {
            return Points_[Index];
        }

        std::vector<std::size_t> range(const PointT &Center, coord_type Radius, std::size_t N,
                                       const std::unordered_set<std::size_t> &Ignore) const override
        {
            std::vector<std::size_t> Result;
            RangeImpl(Center, Radius, N,
                      [&Ignore](std::size_t Idx) { return Ignore.find(Idx) != Ignore.cend(); },
                      Result);
            return Result;
        }

        std::vector<std::size_t> closestPointInSphere(
            const PointT &Center, coord_type Radius, const PointT &Point,
            const std::unordered_set<std::size_t> &Ignore) const override
        {
            std::size_t FoundIdx = 0;
            if(ClosestPointInSphereImpl(
                   Center, Radius, Point,
                   [&Ignore](std::size_t Idx) { return Ignore.find(Idx) != Ignore.cend(); },
                   FoundIdx))
            {
                return std::vector<std::size_t>({FoundIdx});
            }
            return std::vector<std::size_t>();
        }

        inline void RangeWithBitset(const PointT &Center, coord_type Radius, std::size_t N,
                                    const DensePointBitset *Ignore,
                                    std::vector<std::size_t> &Out) const
        {
            if(Ignore == nullptr)
            {
                RangeImpl(Center, Radius, N, [](std::size_t) noexcept { return false; }, Out);
            }
            else
            {
                RangeImpl(Center, Radius, N,
                          [Ignore](std::size_t Idx) noexcept { return Ignore->Test(Idx); },
                          Out);
            }
        }

        inline bool ClosestPointInSphereWithBitset(const PointT &Center, coord_type Radius,
                                                   const PointT &Point,
                                                   const DensePointBitset *Ignore,
                                                   std::size_t &OutIndex) const
        {
            if(Ignore == nullptr)
            {
                return ClosestPointInSphereImpl(
                    Center, Radius, Point, [](std::size_t) noexcept { return false; }, OutIndex);
            }
            return ClosestPointInSphereImpl(
                Center, Radius, Point,
                [Ignore](std::size_t Idx) noexcept { return Ignore->Test(Idx); },
                OutIndex);
        }

        // Matches OctTree<IndexedVector<PointT>>::closestPointDistance(point, includeSelf) bit-for-bit.
        coord_type ClosestPointDistance(const PointT &Point, bool IncludeSelf = false) const
        {
            coord_type ClosestDistSq = std::numeric_limits<coord_type>::max();
            if(Nodes_.empty())
            {
                return std::sqrt(ClosestDistSq);
            }
            constexpr coord_type SelfEps = static_cast<coord_type>(1e-12);
            constexpr coord_type SelfEpsSq = SelfEps * SelfEps;
            const auto HeapGreater = [](const HeapEntry &A, const HeapEntry &B) noexcept {
                return A.DistSq > B.DistSq;
            };

            auto &Heap = SearchHeap();
            Heap.clear();
            const coord_type RootDistSq = BoxDistanceSquared(Nodes_[0], Point);
            Heap.push_back(HeapEntry{RootDistSq, ~std::int32_t{0}});

            while(!Heap.empty())
            {
                std::pop_heap(Heap.begin(), Heap.end(), HeapGreater);
                const HeapEntry Current = Heap.back();
                Heap.pop_back();

                if(Current.DistSq >= ClosestDistSq)
                {
                    break;
                }

                const FlatOctNode &Node = Nodes_[static_cast<std::size_t>(~Current.Code)];
                for(int c = 0; c < 8; ++c)
                {
                    const std::int32_t ChildCode = Node.Child[c];
                    if(ChildCode == kEmptyChild)
                    {
                        continue;
                    }
                    if(ChildCode < 0)
                    {
                        const coord_type ChildDistSq =
                            BoxDistanceSquared(Nodes_[static_cast<std::size_t>(~ChildCode)], Point);
                        if(ChildDistSq < ClosestDistSq)
                        {
                            Heap.push_back(HeapEntry{ChildDistSq, ChildCode});
                            std::push_heap(Heap.begin(), Heap.end(), HeapGreater);
                        }
                    }
                    else
                    {
                        const std::size_t EntryU = static_cast<std::size_t>(ChildCode);
                        if(EntryU < Points_.size())
                        {
                            const coord_type ActualDistSq = ExactLeafDistSq(Points_[EntryU], Point);
                            if(!IncludeSelf && ActualDistSq < SelfEpsSq)
                            {
                                continue;
                            }
                            if(ActualDistSq < ClosestDistSq)
                            {
                                ClosestDistSq = ActualDistSq;
                            }
                        }
                        else
                        {
                            const auto &Bucket = OverflowBuckets_[EntryU - Points_.size()];
                            for(std::uint32_t PtIdx : Bucket)
                            {
                                const coord_type ActualDistSq = ExactLeafDistSq(Points_[PtIdx], Point);
                                if(!IncludeSelf && ActualDistSq < SelfEpsSq)
                                {
                                    continue;
                                }
                                if(ActualDistSq < ClosestDistSq)
                                {
                                    ClosestDistSq = ActualDistSq;
                                }
                            }
                        }
                    }
                }
            }

            Heap.clear();
            return std::sqrt(ClosestDistSq);
        }

        // Index of the closest point in the tree to Point (thread-safe).
        std::size_t ClosestPointIndex(const PointT &Point) const
        {
            coord_type ClosestDistSq = std::numeric_limits<coord_type>::max();
            std::size_t ClosestIdx = 0;
            if(Nodes_.empty())
            {
                return ClosestIdx;
            }
            const auto HeapGreater = [](const HeapEntry &A, const HeapEntry &B) noexcept {
                return A.DistSq > B.DistSq;
            };
            auto &Heap = SearchHeap();
            Heap.clear();
            Heap.push_back(HeapEntry{BoxDistanceSquared(Nodes_[0], Point), ~std::int32_t{0}});
            while(!Heap.empty())
            {
                std::pop_heap(Heap.begin(), Heap.end(), HeapGreater);
                const HeapEntry Current = Heap.back();
                Heap.pop_back();
                if(Current.DistSq >= ClosestDistSq)
                {
                    break;
                }
                const FlatOctNode &Node = Nodes_[static_cast<std::size_t>(~Current.Code)];
                for(int c = 0; c < 8; ++c)
                {
                    const std::int32_t ChildCode = Node.Child[c];
                    if(ChildCode == kEmptyChild)
                    {
                        continue;
                    }
                    if(ChildCode < 0)
                    {
                        const coord_type ChildDistSq =
                            BoxDistanceSquared(Nodes_[static_cast<std::size_t>(~ChildCode)], Point);
                        if(ChildDistSq < ClosestDistSq)
                        {
                            Heap.push_back(HeapEntry{ChildDistSq, ChildCode});
                            std::push_heap(Heap.begin(), Heap.end(), HeapGreater);
                        }
                    }
                    else
                    {
                        const std::size_t EntryU = static_cast<std::size_t>(ChildCode);
                        if(EntryU < Points_.size())
                        {
                            const coord_type ActualDistSq = ExactLeafDistSq(Points_[EntryU], Point);
                            if(ActualDistSq < ClosestDistSq)
                            {
                                ClosestDistSq = ActualDistSq;
                                ClosestIdx = EntryU;
                            }
                        }
                        else
                        {
                            const auto &Bucket = OverflowBuckets_[EntryU - Points_.size()];
                            for(std::uint32_t PtIdx : Bucket)
                            {
                                const coord_type ActualDistSq = ExactLeafDistSq(Points_[PtIdx], Point);
                                if(ActualDistSq < ClosestDistSq)
                                {
                                    ClosestDistSq = ActualDistSq;
                                    ClosestIdx = PtIdx;
                                }
                            }
                        }
                    }
                }
            }
            Heap.clear();
            return ClosestIdx;
        }

    private:
        struct HeapEntry
        {
            coord_type DistSq;
            std::int32_t Code;
        };

        static inline bool AreNearEqualIVec(const PointT &A, const PointT &B) noexcept
        {
            constexpr coord_type Eps = static_cast<coord_type>(1e-12);
            return (std::abs(A.x - B.x) < Eps) &&
                   (std::abs(A.y - B.y) < Eps) &&
                   (std::abs(A.z - B.z) < Eps);
        }

        static inline bool SameBoxBits(const FlatOctNode &A, const FlatOctNode &B) noexcept
        {
            return (std::memcmp(A.Min, B.Min, sizeof(A.Min)) == 0) &&
                   (std::memcmp(A.Max, B.Max, sizeof(A.Max)) == 0);
        }

        static inline int ChildDirection(const FlatOctNode &Node, const PointT &P) noexcept
        {
            const coord_type Half = static_cast<coord_type>(2);
            const coord_type MidX = (Node.Min[0] + Node.Max[0]) / Half;
            const coord_type MidY = (Node.Min[1] + Node.Max[1]) / Half;
            const coord_type MidZ = (Node.Min[2] + Node.Max[2]) / Half;
            return ((MidX < P.x) ? 4 : 0) | ((MidY < P.y) ? 2 : 0) | ((MidZ < P.z) ? 1 : 0);
        }

        static inline void ComputeChildBox(const FlatOctNode &Parent, int ChildNum,
                                           FlatOctNode &Out) noexcept
        {
            const coord_type Half = static_cast<coord_type>(2);
            for(int i = 0; i < 3; ++i)
            {
                const coord_type Mid = (Parent.Min[i] + Parent.Max[i]) / Half;
                if((ChildNum >> (2 - i)) & 1)
                {
                    Out.Min[i] = Mid;
                    Out.Max[i] = Parent.Max[i];
                }
                else
                {
                    Out.Min[i] = Parent.Min[i];
                    Out.Max[i] = Mid;
                }
            }
            for(int c = 0; c < 8; ++c)
            {
                Out.Child[c] = kEmptyChild;
            }
        }

        static inline bool SphereIntersectsBox(const FlatOctNode &Node, const PointT &Center,
                                               coord_type RadiusSqTol) noexcept
        {
            coord_type Dist = 0;
            const coord_type C[3] = {Center.x, Center.y, Center.z};
            for(int i = 0; i < 3; ++i)
            {
                coord_type Closest;
                if(C[i] < Node.Min[i])
                {
                    Closest = Node.Min[i];
                }
                else if(C[i] <= Node.Max[i])
                {
                    Closest = C[i];
                }
                else
                {
                    Closest = Node.Max[i];
                }
                coord_type Diff = Closest - C[i];
                Diff *= Diff;
                Dist += Diff;
            }
            return Dist <= RadiusSqTol;
        }

        static inline bool SphereIntersectsPoint(const PointT &P, const PointT &Center,
                                                 coord_type RadiusSqTol) noexcept
        {
            coord_type Dist = 0;
            coord_type Dx = P.x - Center.x;
            Dx *= Dx;
            Dist += Dx;
            coord_type Dy = P.y - Center.y;
            Dy *= Dy;
            Dist += Dy;
            coord_type Dz = P.z - Center.z;
            Dz *= Dz;
            Dist += Dz;
            return Dist <= RadiusSqTol;
        }

        static inline coord_type BoxDistanceSquared(const FlatOctNode &Node,
                                                    const PointT &Point) noexcept
        {
            const coord_type Q[3] = {Point.x, Point.y, Point.z};
            coord_type Closest[3];
            for(int i = 0; i < 3; ++i)
            {
                if(Q[i] < Node.Min[i])
                {
                    Closest[i] = Node.Min[i];
                }
                else if(Q[i] < Node.Max[i])
                {
                    Closest[i] = Q[i];
                }
                else
                {
                    Closest[i] = Node.Max[i];
                }
            }
            #ifdef USE_VCL_VECTORIZATION
                const coord_type Dx = Closest[0] - Q[0];
                const coord_type Dy = Closest[1] - Q[1];
                const coord_type Dz = Closest[2] - Q[2];
                return (Dx * Dx + Dy * Dy) + Dz * Dz;
            #else
                coord_type Dist = 0;
                for(int i = 0; i < 3; ++i)
                {
                    const coord_type Diff = Q[i] - Closest[i];
                    Dist += Diff * Diff;
                }
                return Dist;
            #endif
        }

        static inline coord_type PointDistanceSquared(const PointT &P,
                                                      const PointT &Point) noexcept
        {
            #ifdef USE_VCL_VECTORIZATION
                const coord_type Dx = P.x - Point.x;
                const coord_type Dy = P.y - Point.y;
                const coord_type Dz = P.z - Point.z;
                return (Dx * Dx + Dy * Dy) + Dz * Dz;
            #else
                coord_type Dist = 0;
                const coord_type Dx = Point.x - P.x;
                Dist += Dx * Dx;
                const coord_type Dy = Point.y - P.y;
                Dist += Dy * Dy;
                const coord_type Dz = Point.z - P.z;
                Dist += Dz * Dz;
                return Dist;
            #endif
        }

        // Exact OctTree::getClosestPointInfo leaf formula (OctTree.hpp:1133-1136).
        static inline coord_type ExactLeafDistSq(const PointT &Leaf,
                                                 const PointT &Point) noexcept
        {
            const coord_type Dx = Leaf.x - Point.x;
            const coord_type Dy = Leaf.y - Point.y;
            const coord_type Dz = Leaf.z - Point.z;
            return Dx * Dx + Dy * Dy + Dz * Dz;
        }

        void Build(const std::vector<PointT> &Points, const PointT &LL, const PointT &UR)
        {
            constexpr std::size_t kMaxInt32 =
                static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max());
            if(Points.size() >= kMaxInt32)
            {
                throw SpatialDsError("FlatOctTreeFinder: point count exceeds int32 range");
            }

            Points_ = Points;
            TreeSize_ = Points_.size();
            Nodes_.clear();
            OverflowBuckets_.clear();
            Nodes_.reserve(Points_.size() / 2u + 16u);

            FlatOctNode Root;
            Root.Min[0] = LL.x;
            Root.Min[1] = LL.y;
            Root.Min[2] = LL.z;
            Root.Max[0] = UR.x;
            Root.Max[1] = UR.y;
            Root.Max[2] = UR.z;
            for(int c = 0; c < 8; ++c)
            {
                Root.Child[c] = kEmptyChild;
            }
            Nodes_.push_back(Root);

            for(std::size_t PointIdx = 0; PointIdx < Points_.size(); ++PointIdx)
            {
                const PointT &P = Points_[PointIdx];
                if(P.x < Root.Min[0] || P.x > Root.Max[0] ||
                   P.y < Root.Min[1] || P.y > Root.Max[1] ||
                   P.z < Root.Min[2] || P.z > Root.Max[2])
                {
                    SpatialDsError Err("FlatOctTreeFinder: point is outside root bounding box");
                    Err.addEntry("Point", P);
                    throw Err;
                }

                std::size_t NodeIdx = 0;
                int Depth = 0;
                while(true)
                {
                    const int Dir = ChildDirection(Nodes_[NodeIdx], P);
                    const std::int32_t Entry = Nodes_[NodeIdx].Child[Dir];
                    if(Entry == kEmptyChild)
                    {
                        Nodes_[NodeIdx].Child[Dir] = static_cast<std::int32_t>(PointIdx);
                        break;
                    }
                    if(Entry < 0)
                    {
                        NodeIdx = static_cast<std::size_t>(~Entry);
                        ++Depth;
                        continue;
                    }

                    const std::size_t EntryU = static_cast<std::size_t>(Entry);
                    if(EntryU >= Points_.size())
                    {
                        auto &Bucket = OverflowBuckets_[EntryU - Points_.size()];
                        bool Duplicate = false;
                        for(std::uint32_t ExistingIdx : Bucket)
                        {
                            if(AreNearEqualIVec(Points_[ExistingIdx], P))
                            {
                                Duplicate = true;
                                break;
                            }
                        }
                        if(!Duplicate)
                        {
                            Bucket.push_back(static_cast<std::uint32_t>(PointIdx));
                        }
                        break;
                    }

                    const PointT &Existing = Points_[EntryU];
                    if(AreNearEqualIVec(Existing, P))
                    {
                        break;
                    }

                    FlatOctNode ChildBox;
                    ComputeChildBox(Nodes_[NodeIdx], Dir, ChildBox);
                    if(Depth >= kMaxDepth || SameBoxBits(Nodes_[NodeIdx], ChildBox))
                    {
                        const std::size_t BucketCode = Points_.size() + OverflowBuckets_.size();
                        if(BucketCode >= kMaxInt32)
                        {
                            throw SpatialDsError("FlatOctTreeFinder: overflow bucket limit exceeded");
                        }
                        OverflowBuckets_.push_back(
                            {static_cast<std::uint32_t>(EntryU), static_cast<std::uint32_t>(PointIdx)});
                        Nodes_[NodeIdx].Child[Dir] = static_cast<std::int32_t>(BucketCode);
                        break;
                    }

                    const std::size_t NewNodeIdx = Nodes_.size();
                    if(NewNodeIdx >= kMaxInt32)
                    {
                        throw SpatialDsError("FlatOctTreeFinder: node count exceeds int32 range");
                    }
                    Nodes_.push_back(ChildBox);
                    Nodes_[NodeIdx].Child[Dir] = ~static_cast<std::int32_t>(NewNodeIdx);
                    const int ExistingDir = ChildDirection(Nodes_[NewNodeIdx], Existing);
                    Nodes_[NewNodeIdx].Child[ExistingDir] = static_cast<std::int32_t>(EntryU);
                    NodeIdx = NewNodeIdx;
                    ++Depth;
                }
            }
        }

        template <typename IgnorePred>
        void RangeImpl(const PointT &Center, coord_type Radius, std::size_t N,
                       const IgnorePred &IsIgnored, std::vector<std::size_t> &Out) const
        {
            Out.clear();
            if(Nodes_.empty() || N == 0)
            {
                return;
            }
            constexpr coord_type Eps = static_cast<coord_type>(1e-12);
            const coord_type EffRadius = Radius + Eps;
            const coord_type RadiusSqTol =
                (static_cast<coord_type>(1) + Eps) * (EffRadius * EffRadius);

            if(!SphereIntersectsBox(Nodes_[0], Center, RadiusSqTol))
            {
                return;
            }

            auto &Stack = SearchStack();
            Stack.clear();
            Stack.push_back(~std::int32_t{0});

            while(!Stack.empty() && Out.size() < N)
            {
                const std::int32_t Code = Stack.back();
                Stack.pop_back();

                if(Code >= 0)
                {
                    const std::size_t EntryU = static_cast<std::size_t>(Code);
                    if(EntryU < Points_.size())
                    {
                        Out.push_back(EntryU);
                    }
                    else
                    {
                        const auto &Bucket = OverflowBuckets_[EntryU - Points_.size()];
                        for(std::uint32_t PtIdx : Bucket)
                        {
                            if(!IsIgnored(PtIdx) &&
                               SphereIntersectsPoint(Points_[PtIdx], Center, RadiusSqTol))
                            {
                                Out.push_back(PtIdx);
                                if(Out.size() >= N)
                                {
                                    break;
                                }
                            }
                        }
                    }
                }
                else
                {
                    const FlatOctNode &Node = Nodes_[static_cast<std::size_t>(~Code)];
                    for(int c = 0; c < 8; ++c)
                    {
                        const std::int32_t ChildCode = Node.Child[c];
                        if(ChildCode == kEmptyChild)
                        {
                            continue;
                        }
                        if(ChildCode < 0)
                        {
                            if(SphereIntersectsBox(Nodes_[static_cast<std::size_t>(~ChildCode)],
                                                   Center, RadiusSqTol))
                            {
                                Stack.push_back(ChildCode);
                            }
                        }
                        else
                        {
                            const std::size_t EntryU = static_cast<std::size_t>(ChildCode);
                            if(EntryU < Points_.size())
                            {
                                if(!IsIgnored(EntryU) &&
                                   SphereIntersectsPoint(Points_[EntryU], Center, RadiusSqTol))
                                {
                                    Stack.push_back(ChildCode);
                                }
                            }
                            else
                            {
                                Stack.push_back(ChildCode);
                            }
                        }
                    }
                }
            }

            Stack.clear();
        }

        template <typename IgnorePred>
        bool ClosestPointInSphereImpl(const PointT &Center, coord_type Radius,
                                      const PointT &Point, const IgnorePred &IsIgnored,
                                      std::size_t &OutIndex) const
        {
            if(Nodes_.empty())
            {
                return false;
            }
            constexpr coord_type Eps = static_cast<coord_type>(1e-12);
            const coord_type RadiusSqTol =
                (static_cast<coord_type>(1) + Eps) * (Radius * Radius);

            if(!SphereIntersectsBox(Nodes_[0], Center, RadiusSqTol))
            {
                return false;
            }

            coord_type ClosestDist = std::numeric_limits<coord_type>::max();
            std::size_t ClosestIdx = 0;
            bool Found = false;

            auto &Stack = SearchStack();
            Stack.clear();
            Stack.push_back(~std::int32_t{0});

            while(!Stack.empty())
            {
                const std::int32_t Code = Stack.back();
                Stack.pop_back();

                if(Code >= 0)
                {
                    const std::size_t EntryU = static_cast<std::size_t>(Code);
                    if(EntryU < Points_.size())
                    {
                        const coord_type Dist = PointDistanceSquared(Points_[EntryU], Point);
                        if(Dist < ClosestDist)
                        {
                            ClosestDist = Dist;
                            ClosestIdx = EntryU;
                            Found = true;
                        }
                    }
                    else
                    {
                        const auto &Bucket = OverflowBuckets_[EntryU - Points_.size()];
                        for(std::uint32_t PtIdx : Bucket)
                        {
                            if(IsIgnored(PtIdx))
                            {
                                continue;
                            }
                            const coord_type Dist = PointDistanceSquared(Points_[PtIdx], Point);
                            if(Dist < ClosestDist &&
                               SphereIntersectsPoint(Points_[PtIdx], Center, RadiusSqTol))
                            {
                                ClosestDist = Dist;
                                ClosestIdx = PtIdx;
                                Found = true;
                            }
                        }
                    }
                }
                else
                {
                    const FlatOctNode &Node = Nodes_[static_cast<std::size_t>(~Code)];
                    for(int c = 0; c < 8; ++c)
                    {
                        const std::int32_t ChildCode = Node.Child[c];
                        if(ChildCode == kEmptyChild)
                        {
                            continue;
                        }
                        if(ChildCode < 0)
                        {
                            const FlatOctNode &ChildNode =
                                Nodes_[static_cast<std::size_t>(~ChildCode)];
                            const coord_type Dist = BoxDistanceSquared(ChildNode, Point);
                            if(Dist < ClosestDist &&
                               SphereIntersectsBox(ChildNode, Center, RadiusSqTol))
                            {
                                Stack.push_back(ChildCode);
                            }
                        }
                        else
                        {
                            const std::size_t EntryU = static_cast<std::size_t>(ChildCode);
                            if(EntryU < Points_.size())
                            {
                                if(!IsIgnored(EntryU))
                                {
                                    const coord_type Dist =
                                        PointDistanceSquared(Points_[EntryU], Point);
                                    if(Dist < ClosestDist &&
                                       SphereIntersectsPoint(Points_[EntryU], Center, RadiusSqTol))
                                    {
                                        Stack.push_back(ChildCode);
                                    }
                                }
                            }
                            else
                            {
                                Stack.push_back(ChildCode);
                            }
                        }
                    }
                }
            }

            Stack.clear();
            if(Found)
            {
                OutIndex = ClosestIdx;
                return true;
            }
            return false;
        }

        static std::vector<std::int32_t> &SearchStack()
        {
            thread_local std::vector<std::int32_t> stack;
            return stack;
        }

        static std::vector<HeapEntry> &SearchHeap()
        {
            thread_local std::vector<HeapEntry> heap;
            return heap;
        }

        std::vector<PointT> Points_;
        std::vector<FlatOctNode> Nodes_;
        std::vector<std::vector<std::uint32_t>> OverflowBuckets_;
        std::size_t TreeSize_ = 0;
    };
}

#endif // MADVORO_FLAT_OCT_TREE_FINDER_HPP
