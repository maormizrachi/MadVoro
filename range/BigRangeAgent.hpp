#ifndef BIG_RANGE_AGENT_HPP
#define BIG_RANGE_AGENT_HPP

#include "finders/RangeFinder.hpp"
#include "finders/utils/IndexedVector.hpp"
#include "exception/MadVoroException.hpp"
#ifdef MADVORO_WITH_MPI
    #include <MeshDecomposer3D/environment/EnvironmentAgent.hpp>
    #include <MeshDecomposer3D/environment/hilbert/HilbertTreeEnvAgent.hpp>
    #include <mpi_utils/queryAgent/BusyWaitQueryAgent.hpp>
    #include <mpi_utils/queryAgent/WaitUntilAnsweredQueryAgent.hpp>
    #include <mpi_utils/queryAgent/BuffersManagerQueryAgent.hpp>
    #include <mpi_utils/queryAgent/ThreePhasesQueryAgent.hpp>
    #include <MeshDecomposer3D/environment/hilbert/DistributedOctEnvAgent.hpp> 
    #include "SentPointsContainer.hpp"
    #include <mpi_utils/serialize/Serializer.hpp>
#endif // MADVORO_WITH_MPI

#include "RangeQueryData.h"
#include "FlatOctTreeFinder.hpp"
#include "ParallelAnswers.hpp"
#include <array>
#include <chrono>
#include <cstdint>
#include <sstream>
#include <string>
#include <boost/container/flat_map.hpp>

template <typename PointT>
struct BigRangeQueryData : public RangeQueryData<PointT>
{
    using coord_type = typename PointT::coord_type;

    PointT originalPoint;
    bool askOnlyClose;

    friend inline std::ostream &operator<<(std::ostream &stream, const BigRangeQueryData &query)
    {
        return stream << "[BIG, point is " << query.originalPoint << ", sphere is (center = " << query.center << ", r = " << query.radius << ")]";
    }

    BigRangeQueryData(size_t pointIdx, const PointT &center, coord_type radius, const PointT &originalPoint, bool askOnlyClose): RangeQueryData<PointT>(pointIdx, center, radius), originalPoint(originalPoint), askOnlyClose(askOnlyClose)
    {}
    
    BigRangeQueryData(): RangeQueryData<PointT>(), originalPoint(PointT()), askOnlyClose(false)
    {}

    #ifdef MADVORO_WITH_MPI
        force_inline size_t dump(Serializer *serializer) const override
        {
            size_t bytes = 0;
            bytes += serializer->insert(this->pointIdx);
            bytes += serializer->insert(this->originalPoint);
            bytes += serializer->insert(this->center);
            bytes += serializer->insert(this->radius);
            bytes += serializer->insert(this->askOnlyClose);
            bytes += DumpImageTranslation(serializer, this->imageTranslation);
            return bytes;
        }

        force_inline size_t load(const Serializer *serializer, std::size_t byteOffset) override
        {
            size_t bytes = 0;
            bytes += serializer->extract(this->pointIdx, byteOffset);
            bytes += serializer->extract(this->originalPoint, byteOffset + bytes);
            bytes += serializer->extract(this->center, byteOffset + bytes);
            bytes += serializer->extract(this->radius, byteOffset + bytes);
            bytes += serializer->extract(this->askOnlyClose, byteOffset + bytes);
            bytes += LoadImageTranslation(serializer, byteOffset + bytes, this->imageTranslation);
            return bytes;
        }
    #endif // MADVORO_WITH_MPI
};

/**
 * The range agent is responsible for running batches of range queries. A batch is a collection of queries, and a range query is an instance of the `RangeQueryData` class, containing a point and a requested radius.
 * The range agent switches between roles - sending queries, receiving answers, and answering for incoming queries. It also supports duplications removal, and returns the results rearranged by processes (what are the points that were received from each one, and what points I sent to each one).
 * In order to answer for incoming requests, a range finder is required. A range finder is an object which holds a list of points, and can answer for range queries.
*/
template <typename PointT>
class BigRangeAgent
{
    using coord_type = typename PointT::coord_type;

private:
    class BigRangeAnswerAgent
        #ifdef MADVORO_WITH_MPI
            : public AnswerAgent<BigRangeQueryData<PointT>, PointT>
        #endif // MADVORO_WITH_MPI
    {
        friend class RangeAgent;

    public:
        #ifdef MADVORO_WITH_MPI
            BigRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder,
                                SentPointsContainer &pointsContainer,
                                const MPI_Comm &comm = MPI_COMM_WORLD):
                pointsContainer(pointsContainer),
                rangeFinder(rangeFinder),
                flatFinder_(dynamic_cast<const MadVoro::FlatOctTreeFinder<PointT> *>(rangeFinder))
            { (void)comm; }
        #else // MADVORO_WITH_MPI
            explicit BigRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder):
                rangeFinder(rangeFinder),
                flatFinder_(dynamic_cast<const MadVoro::FlatOctTreeFinder<PointT> *>(rangeFinder))
            {}
        #endif // MADVORO_WITH_MPI

        // the point in the query's sphere closest to its point that `ignore` does not have (if any)
        std::vector<size_t> Find(const BigRangeQueryData<PointT> &query, const std::unordered_set<size_t> &ignore) const
        {
            return this->rangeFinder->closestPointInSphere(PointT(query.center.x, query.center.y, query.center.z), query.radius, PointT(query.originalPoint.x, query.originalPoint.y, query.originalPoint.z), ignore);
        }

        std::vector<size_t> FindBitset(const BigRangeQueryData<PointT> &query, const MadVoro::DensePointBitset &ignore) const
        {
            std::vector<size_t> out;
            const MadVoro::DensePointBitset *ignorePtr = (ignore.Size() == 0) ? nullptr : &ignore;
            size_t foundIdx = 0;
            if(this->flatFinder_->ClosestPointInSphereWithBitset(
                   PointT(query.center.x, query.center.y, query.center.z),
                   query.radius,
                   PointT(query.originalPoint.x, query.originalPoint.y, query.originalPoint.z),
                   ignorePtr, foundIdx))
            {
                out.push_back(foundIdx);
            }
            return out;
        }

        // the answers to the rank's own queries, as one after the other would (an answer has at most one point: one taken before is asked again)
        std::vector<std::vector<size_t>> selfBatchAnswer(const std::vector<BigRangeQueryData<PointT>> &queries, std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES> &ignoreSets)
        {
            return range_detail::ParallelAnswers(queries.size(),
                [&](std::size_t i, const std::unordered_set<size_t> &ignore) { return this->Find(queries[i], ignore); },
                [&](std::size_t i) -> std::unordered_set<size_t> & { return ignoreSets[ImageCode(queries[i].imageTranslation)]; },
                [](std::size_t) { return std::size_t(1); },
                [](std::size_t, std::vector<size_t> &found, std::unordered_set<size_t> &ignore)
                {
                    ignore.insert(found.begin(), found.end());
                });
        }

        std::vector<std::vector<size_t>> selfBatchAnswerBitset(
            const std::vector<BigRangeQueryData<PointT>> &queries,
            std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
            size_t pointCount)
        {
            return range_detail::ParallelAnswers(queries.size(),
                [&](std::size_t i, const MadVoro::DensePointBitset &ignore) { return this->FindBitset(queries[i], ignore); },
                [&](std::size_t i) -> MadVoro::DensePointBitset & { return ignoreBitsets[ImageCode(queries[i].imageTranslation)]; },
                [](std::size_t) { return std::size_t(1); },
                [pointCount](std::size_t, std::vector<size_t> &found, MadVoro::DensePointBitset &ignore)
                {
                    if(!found.empty())
                    {
                        if(ignore.Size() == 0)
                        {
                            ignore.Reset(pointCount);
                        }
                        for(const size_t idx : found)
                        {
                            ignore.Set(idx);
                        }
                    }
                });
        }

        #ifdef MADVORO_WITH_MPI
            std::vector<PointT> answer(const BigRangeQueryData<PointT> &query, int _rank) override
            {
                const PointT center(query.center.x, query.center.y, query.center.z);
                const PointT orig(query.originalPoint.x, query.originalPoint.y, query.originalPoint.z);
                const int code = ImageCode(query.imageTranslation);
                std::vector<PointT> result;
                if(this->flatFinder_ != nullptr)
                {
                    const MadVoro::DensePointBitset *ignore =
                        this->pointsContainer.getSentBitsetRank(_rank, code);
                    size_t foundIdx = 0;
                    if(this->flatFinder_->ClosestPointInSphereWithBitset(
                           center, query.radius, orig, ignore, foundIdx))
                    {
                        if(this->pointsContainer.addPointAsSentBitset(_rank, foundIdx, code))
                        {
                            const PointT &pt = this->flatFinder_->getPoint(foundIdx);
                            result.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
                        }
                    }
                    return result;
                }
                std::unordered_set<size_t> ignoreSet;
                if(const MadVoro::DensePointBitset *ignore = this->pointsContainer.getSentBitsetRank(_rank, code))
                {
                    for(size_t idx : this->pointsContainer.getSentDataRank(_rank))
                    {
                        if(ignore->Test(idx))
                        {
                            ignoreSet.insert(idx);
                        }
                    }
                }
                const std::vector<size_t> indicesResult = this->pointsContainer.addPointsAsSent(_rank, this->Find(query, ignoreSet), code);
                result.reserve(indicesResult.size());
                for(const size_t &pointIdx : indicesResult)
                {
                    const PointT &pt = this->rangeFinder->getPoint(pointIdx);
                    result.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
                }
                return result;
            }

            // (see AnswerAgent)
            void beforeAnsweringRanks(const std::vector<int> &ranks) override { this->pointsContainer.addRanksBeforeAnswering(ranks); }
            void afterAnsweringRanks(const std::vector<int> &ranksGivenPoints) override { this->pointsContainer.keepRanksGivenPoints(ranksGivenPoints); }
        #endif // MADVORO_WITH_MPI

    private:
        #ifdef MADVORO_WITH_MPI
            SentPointsContainer &pointsContainer;
        #endif // MADVORO_WITH_MPI
        const RangeFinder<PointT> *rangeFinder = nullptr;
        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder_ = nullptr;
    };

    #ifdef MADVORO_WITH_MPI
        class BigRangeTalkAgent : public TalkAgent<BigRangeQueryData<PointT>>
        {
        public:
            template<typename K, typename V>
            using _map = boost::container::flat_map<K, V>;

            BigRangeTalkAgent(const std::shared_ptr<EnvironmentAgent<PointT>> envAgent,         
                            #ifdef MADVORO_WITH_MPI
                                const MPI_Comm &comm = MPI_COMM_WORLD
                            #endif // MADVORO_WITH_MPI
                            ): envAgent(envAgent), supportsFurthestClosestRanks(false)
            {
                #ifdef MADVORO_WITH_MPI
                    MPI_Comm_rank(comm, &this->rank);
                    MPI_Comm_size(comm, &this->size);
                #else
                    this->rank = 0;
                    this->size = 1;
                #endif // MADVORO_WITH_MPI

                const DistributedOctEnvironmentAgent<PointT> *distribuedOctEnvAgent = dynamic_cast<const DistributedOctEnvironmentAgent<PointT>*>(this->envAgent.get());
                if(distribuedOctEnvAgent != nullptr)
                {
                    this->supportsFurthestClosestRanks = true;
                    this->getFurthestClosestRanks = [distribuedOctEnvAgent](const PointT &point){return distribuedOctEnvAgent->getClosestFurthestPointsByRanks(point);};
                    // The restricted lookup exists for the distributed oct tree only; the Hilbert tree agent keeps the
                    // dense scan in every mode.
                    this->octEnvAgent = distribuedOctEnvAgent;
                }
                const HilbertTreeEnvironmentAgent<PointT> *hilbertTreeEnvAgent = dynamic_cast<const HilbertTreeEnvironmentAgent<PointT>*>(this->envAgent.get());
                if(hilbertTreeEnvAgent != nullptr)
                {
                    this->supportsFurthestClosestRanks = true;
                    this->getFurthestClosestRanks = [hilbertTreeEnvAgent](const PointT &point){return hilbertTreeEnvAgent->getClosestFurthestPointsByRanks(point);};
                    this->octEnvAgent = nullptr;
                }
            };

            // Diagnostics: distinct points that entered the closest-rank lookup in this build (one per point; count only grows).
            inline size_t GetClosestRanksCacheSize() const{return (this->usesRestricted()) ? this->sparseCache.size() : this->resultCache.size();}
            // Diagnostics of the restricted lookup, cumulative over the agent's life: owner pairs
            // evaluated, leaves visited, seconds in the lookup excluding the index build (only while timing), seconds
            // building the per-owner leaf index, and the routing tree's leaf count.
            inline size_t GetOwnerEvaluations() const{return this->ownerEvaluations;}
            inline size_t GetLeafEvaluations() const{return this->leafEvaluations;}
            inline double GetDistanceSeconds() const{return this->distanceSeconds;}
            inline double GetIndexBuildSeconds() const{return this->indexBuildSeconds;}
            inline size_t GetIndexedLeafCount() const{return this->indexedLeafCount;}
            inline void SetTiming(bool Timing){this->timing = Timing;}
            inline void BeginPrunedTracking(size_t expectedQueries, std::uint16_t directFanoutLimit = 0) const
            {
                this->lastBatchPruned_.clear();
                this->lastBatchPruned_.reserve(expectedQueries);
                this->trackBatchPruned_ = true;
                this->directFanoutLimit_ = directFanoutLimit;
            }
            inline void EndPrunedTracking() const
            {
                this->trackBatchPruned_ = false;
                this->directFanoutLimit_ = 0;
            }
            inline const std::vector<std::uint8_t> &GetLastBatchPruned() const
            {
                return this->lastBatchPruned_;
            }

            inline typename EnvironmentAgent<PointT>::RanksSet getTalkList(const BigRangeQueryData<PointT> &query) const override
            {
                if(std::isnan(query.center.x) or std::isnan(query.center.y) or std::isnan(query.center.z))
                {
                    MadVoro::Exception::MadVoroException eo("In BigRangeTalkAgent, should not reach here, since the query center is NaN");
                    eo.addEntry("Query", query);
                    throw eo;
                }
                
                typename EnvironmentAgent<PointT>::RanksSet intersectingRanks = this->envAgent->getIntersectingRanks(PointT(query.center.x, query.center.y, query.center.z), query.radius);
                if(intersectingRanks.empty())
                {
                    throw MadVoro::Exception::MadVoroException("In range talk agent, should not reach here: the intersecting ranks list should at least contain the rank itself");
                }

                if(intersectingRanks.size() == 1)
                {
                    if(this->trackBatchPruned_)
                    {
                        this->lastBatchPruned_.push_back(0);
                    }
                    return intersectingRanks;
                }
                
                if(not this->supportsFurthestClosestRanks)
                {
                    if(this->trackBatchPruned_)
                    {
                        this->lastBatchPruned_.push_back(0);
                    }
                    return intersectingRanks;
                }
                
                if(not query.askOnlyClose)
                {
                    if(this->trackBatchPruned_)
                    {
                        this->lastBatchPruned_.push_back(0);
                    }
                    return intersectingRanks;
                }

                // Fanout-gated askOnlyClose (active only when directFanoutLimit_ > 0, i.e. partial builds):
                // normal clipped vertices touching <= directFanoutLimit_ remote ranks query all of them directly
                // on Round 2 (eliminating the Round-3 verify round), while huge un-clipped outliers still prune.
                if(this->directFanoutLimit_ > 0)
                {
                    std::size_t remoteIntersecting = 0;
                    for(const int &_rank : intersectingRanks)
                    {
                        if(_rank != this->rank)
                        {
                            ++remoteIntersecting;
                        }
                    }
                    if(remoteIntersecting <= static_cast<std::size_t>(this->directFanoutLimit_))
                    {
                        if(this->trackBatchPruned_)
                        {
                            this->lastBatchPruned_.push_back(0);
                        }
                        return intersectingRanks;
                    }
                }

                typename EnvironmentAgent<PointT>::RanksSet selected;
                if(not this->usesRestricted())
                {
                    auto it = this->resultCache.find(query.pointIdx);
                    if(it == this->resultCache.end())
                    {
                        this->resultCache.emplace(query.pointIdx, this->getFurthestClosestRanks(query.originalPoint));
                        it = this->resultCache.find(query.pointIdx);
                    }
                    const typename HilbertCurveEnvironmentAgent<PointT>::DistancesVector &distances = (*it).second;
                    selected = this->selectCloseRanks(query, intersectingRanks, [&distances](int _rank) -> const std::pair<coord_type, coord_type>& {return distances[_rank];});
                }
                else
                {
                    // Restricted lookup via per-owner leaf index for DistributedOctEnvironmentAgent.
                    // The entry of a point keeps the point of its first query, as the dense cache does,
                    // and gains the owners of later queries of the same point (other tetrahedra).
                    auto sit = this->sparseCache.find(query.pointIdx);
                    if(sit == this->sparseCache.end())
                    {
                        SparseEntry newEntry;
                        newEntry.point = query.originalPoint;
                        sit = this->sparseCache.emplace(query.pointIdx, std::move(newEntry)).first;
                    }
                    SparseEntry &entry = (*sit).second;
                    this->fillOwners(entry, intersectingRanks);
                    selected = this->selectCloseRanks(query, intersectingRanks, [&entry](int _rank) -> const std::pair<coord_type, coord_type>& {return (*entry.owners.find(_rank)).second;});
                }

                if(this->trackBatchPruned_)
                {
                    size_t remoteIntersecting = 0;
                    for(const int &_rank : intersectingRanks)
                    {
                        if(_rank != this->rank)
                        {
                            ++remoteIntersecting;
                        }
                    }
                    size_t remoteSelected = 0;
                    for(const int &_rank : selected)
                    {
                        if(_rank != this->rank)
                        {
                            ++remoteSelected;
                        }
                    }
                    this->lastBatchPruned_.push_back((remoteSelected < remoteIntersecting) ? static_cast<std::uint8_t>(1) : static_cast<std::uint8_t>(0));
                }
                return selected;
            }

        private:
            struct SparseEntry
            {
                PointT point;
                boost::container::flat_map<int, std::pair<coord_type, coord_type>> owners;
            };

            inline bool usesRestricted() const{return this->octEnvAgent != nullptr;}

            // Evaluates the owners of `ranks` that the entry does not hold yet.
            inline void fillOwners(SparseEntry &entry, const typename EnvironmentAgent<PointT>::RanksSet &ranks) const
            {
                bool missing = false;
                for(const int &_rank : ranks)
                {
                    if(entry.owners.find(_rank) == entry.owners.end())
                    {
                        missing = true;
                        break;
                    }
                }
                if(not missing)
                {
                    return;
                }
                const auto &tree = this->octEnvAgent->getOctTree();
                if(not tree->hasOwnerLeafIndex())
                {
                    const auto indexStart = std::chrono::steady_clock::now();
                    tree->buildOwnerLeafIndex();
                    this->indexBuildSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - indexStart).count();
                }
                this->indexedLeafCount = tree->getIndexedLeafCount();
                std::chrono::steady_clock::time_point lookupStart;
                if(this->timing)
                {
                    lookupStart = std::chrono::steady_clock::now();
                }
                for(const int &_rank : ranks)
                {
                    if(entry.owners.find(_rank) != entry.owners.end())
                    {
                        continue;
                    }
                    entry.owners.emplace(_rank, tree->getClosestLeafBoundsOfRank(entry.point, _rank, this->leafEvaluations));
                    ++this->ownerEvaluations;
                }
                if(this->timing)
                {
                    this->distanceSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - lookupStart).count();
                }
            }

            // The selection of the closest ranks: each non-self intersecting rank supplies
            // (closestDist, upperBound) squared-distance bounds to its closest point (for DistributedOctTree,
            // upperBound = min_L furthestDist(point, L) across the rank's non-empty leaves, staying tight even
            // under multi-segment Hilbert partitions). Every intersecting rank whose closestDist is within the
            // tightest non-self upper bound is asked on round 1; any pruned rank is verified on the next round
            // via lastBatchPruned_.
            template<typename PairOf>
            inline typename EnvironmentAgent<PointT>::RanksSet selectCloseRanks(const BigRangeQueryData<PointT> &query, const typename EnvironmentAgent<PointT>::RanksSet &intersectingRanks, const PairOf &pairOf) const
            {
                const coord_type maxVal = std::numeric_limits<coord_type>::max();
                coord_type minDist = maxVal;
                coord_type closestDistThreshold = maxVal;
                int minDistRank = std::numeric_limits<int>::max();
                for(const int &_rank : intersectingRanks)
                {
                    if(_rank == this->rank)
                    {
                        continue;
                    }
                    const std::pair<coord_type, coord_type> &bounds = pairOf(_rank);
                    if(bounds.first < minDist)
                    {
                        minDist = bounds.first;
                        minDistRank = _rank;
                    }
                    if(bounds.second >= bounds.first && bounds.second < closestDistThreshold)
                    {
                        closestDistThreshold = bounds.second;
                    }
                }
                if(minDistRank >= this->size)
                {
                    MadVoro::Exception::MadVoroException eo("In BigRangeTalkAgent, should not reach here, since size of intersectingRanks is > 1");
                    eo.addEntry("Query", query);
                    eo.addEntry("minDistRank", minDistRank);
                    eo.addEntry("Size of intersectingRanks", intersectingRanks.size());
                    eo.addEntry("Distances", this->describePairs(intersectingRanks, pairOf));
                    throw eo;
                }
                if(closestDistThreshold == maxVal)
                {
                    closestDistThreshold = pairOf(minDistRank).second;
                }

                constexpr coord_type eps = static_cast<coord_type>(1e-12);
                const coord_type thresholdWithEps =
                    (closestDistThreshold <= coord_type(0))
                    ? closestDistThreshold
                    : ((closestDistThreshold < maxVal / (coord_type(1) + eps))
                       ? (closestDistThreshold * (coord_type(1) + eps))
                       : maxVal);
                typename EnvironmentAgent<PointT>::RanksSet result;
                for(const int &_rank : intersectingRanks)
                {
                    if(pairOf(_rank).first <= thresholdWithEps)
                    {
                        result.insert(_rank);
                    }
                }

                const bool hasSelfInResult = (result.find(this->rank) != result.end());
                if(result.empty() || (hasSelfInResult && result.size() <= 1))
                {
                    MadVoro::Exception::MadVoroException eo("In BigRangeTalkAgent, should not reach here, since `result` must contain at least one additional rank");
                    eo.addEntry("Query", query);
                    eo.addEntry("Distances", this->describePairs(intersectingRanks, pairOf));
                    eo.addEntry("closestDistThreshold", closestDistThreshold);
                    eo.addEntry("Size of result", result.size());
                    eo.addEntry("Size of intersectingRanks", intersectingRanks.size());
                    throw eo;
                }
                return result;
            }

            template<typename PairOf>
            inline std::string describePairs(const typename EnvironmentAgent<PointT>::RanksSet &ranks, const PairOf &pairOf) const
            {
                std::ostringstream text;
                text.precision(17);
                for(const int &_rank : ranks)
                {
                    text << "[" << _rank << ": " << pairOf(_rank).first << ", " << pairOf(_rank).second << "] ";
                }
                return text.str();
            }

            const std::shared_ptr<EnvironmentAgent<PointT>> envAgent;
            mutable _map<size_t, std::vector<std::pair<coord_type, coord_type>>> resultCache;
            mutable _map<size_t, SparseEntry> sparseCache;
            int rank, size;
            bool supportsFurthestClosestRanks;
            const DistributedOctEnvironmentAgent<PointT> *octEnvAgent = nullptr;
            bool timing = false;
            mutable size_t ownerEvaluations = 0;
            mutable size_t leafEvaluations = 0;
            mutable double distanceSeconds = 0;
            mutable double indexBuildSeconds = 0;
            mutable size_t indexedLeafCount = 0;
            mutable std::vector<std::uint8_t> lastBatchPruned_;
            mutable bool trackBatchPruned_ = false;
            mutable std::uint16_t directFanoutLimit_ = 0; // fits in tail padding after bool (0 B struct growth)
            #ifdef MADVORO_WITH_MPI
                std::function<typename HilbertCurveEnvironmentAgent<PointT>::DistancesVector(const PointT&)> getFurthestClosestRanks;
            #endif // MADVORO_WITH_MPI
        };
    #endif // MADVORO_WITH_MPI

public:
    template<typename T>
    using _set = std::unordered_set<T>;

    #ifdef MADVORO_WITH_MPI
        BigRangeAgent(const RangeFinder<PointT> *rangeFinder,
                      const std::shared_ptr<EnvironmentAgent<PointT>> &envAgent,
                      SentPointsContainer &pointsContainer,
                      const MPI_Comm &comm = MPI_COMM_WORLD):
            pointsContainer(pointsContainer)
    #else // MADVORO_WITH_MPI
        explicit BigRangeAgent(const RangeFinder<PointT> *rangeFinder)
    #endif // MADVORO_WITH_MPI
    {
        #ifdef MADVORO_WITH_MPI
            this->ansAgent = new BigRangeAnswerAgent(rangeFinder, pointsContainer, comm);
            this->talkAgent = new BigRangeTalkAgent(envAgent, comm);
            // all of a batch's queries are known at its start: sent together, answered together
            this->queryAgent = new ThreePhasesQueryAgent<BigRangeQueryData<PointT>, PointT>(this->talkAgent, this->ansAgent, false /* dont send messages to self */, comm);
        #else // MADVORO_WITH_MPI
            this->ansAgent = new BigRangeAnswerAgent(rangeFinder);
        #endif // MADVORO_WITH_MPI
    }

    ~BigRangeAgent()
    {
        #ifdef MADVORO_WITH_MPI
            delete this->queryAgent;
            delete this->talkAgent;
        #endif // MADVORO_WITH_MPI
        delete this->ansAgent;
    }

    #ifdef MADVORO_WITH_MPI
        inline QueryBatchInfo<BigRangeQueryData<PointT>, PointT> runBatch(const std::vector<BigRangeQueryData<PointT>> &queries, std::uint16_t directFanoutLimit = 0)
        {
            this->talkAgent->BeginPrunedTracking(queries.size(), directFanoutLimit);
            struct TrackingGuard
            {
                const BigRangeTalkAgent *talk;
                ~TrackingGuard() { talk->EndPrunedTracking(); }
            } guard{this->talkAgent};
            return this->queryAgent->runBatch(queries);
        };

        inline const std::vector<std::uint8_t> &GetLastBatchPruned() const
        {
            return this->talkAgent->GetLastBatchPruned();
        }

        // (see QueryAgent::setParallelFor)
        inline void setParallelFor(typename QueryAgent<BigRangeQueryData<PointT>, PointT>::ParallelFor loop)
        {
            this->queryAgent->setParallelFor(std::move(loop));
        }
    #endif // MADVORO_WITH_MPI

    inline std::vector<std::vector<size_t>> selfBatchAnswer(
        const std::vector<BigRangeQueryData<PointT>> &bigQueriesBatch,
        std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES> &ignoreSets)
    {
        return this->ansAgent->selfBatchAnswer(bigQueriesBatch, ignoreSets);
    }

    inline std::vector<std::vector<size_t>> selfBatchAnswerBitset(
        const std::vector<BigRangeQueryData<PointT>> &bigQueriesBatch,
        std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
        size_t pointCount)
    {
        return this->ansAgent->selfBatchAnswerBitset(bigQueriesBatch, ignoreBitsets, pointCount);
    }

    #ifdef MADVORO_WITH_MPI
        inline std::vector<std::vector<std::size_t>> &getSentPoints(){return this->pointsContainer.getSentData();};
        inline std::vector<std::vector<std::size_t>> &getRecvPoints(){return this->queryAgent->getRecvData();};
        inline std::vector<int> &getSentProc(){return this->pointsContainer.getSentProc();};
        inline std::vector<int> &getRecvProc(){return this->queryAgent->getRecvProc();};

        // Diagnostics only: per-batch record written by runBatch while non-null (see mpi_utils/BatchTrace.hpp).
        inline void SetBatchTrace(QueryBatchTrace *Trace)
        {
            this->BatchTrace = Trace;
            this->queryAgent->SetBatchTrace(Trace);
            this->talkAgent->SetTiming(Trace != nullptr);
        };
        inline const QueryBatchTrace *GetBatchTrace() const{return this->BatchTrace;};
        // Closest-rank computations done so far by the talk agent (its cache only grows): misses of the cache.
        inline size_t GetClosestRanksCacheSize() const{return this->talkAgent->GetClosestRanksCacheSize();};
        // Restricted closest-rank lookup diagnostics (see BigRangeTalkAgent).
        inline const BigRangeTalkAgent &GetTalkAgent() const{return *this->talkAgent;};
    #endif // MADVORO_WITH_MPI

private:
    BigRangeAnswerAgent *ansAgent;
    #ifdef MADVORO_WITH_MPI
        BigRangeTalkAgent *talkAgent;
        QueryAgent<BigRangeQueryData<PointT>, PointT> *queryAgent;
        SentPointsContainer &pointsContainer;
        QueryBatchTrace *BatchTrace = nullptr;
    #endif // MADVORO_WITH_MPI
};

#endif // BIG_RANGE_AGENT_HPP
