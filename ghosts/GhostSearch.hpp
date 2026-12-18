// The search for a mesh's ghost points, round by round (arepo paper, section 2.4)
#ifndef MADVORO_GHOSTS_GHOST_SEARCH_HPP
#define MADVORO_GHOSTS_GHOST_SEARCH_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>
#include <boost/container/flat_map.hpp>
#include <boost/container/flat_set.hpp>
#include <boost/container_hash/hash.hpp>

#include "types.hpp"
#include "builder/BuildDomain.hpp"
#include "elementary/Face3D.hpp"
#include "elementary/PointOps.hpp"
#include "geometry/Intersections.hpp"
#include "range/FlatOctTreeFinder.hpp"
#include "range/SmallRangeAgent.hpp"
#include "range/BigRangeAgent.hpp"
#include "exception/MadVoroException.hpp"

namespace MadVoro
{

template <typename PointT>
using PeriodicIgnoreSets = std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES>;

template <typename PointT>
inline bool SphereIntersectsAABB(const PointT &center, typename PointT::coord_type radius, const PointT &tileLL, const PointT &tileUR)
{
    using coord_type = typename PointT::coord_type;
    coord_type d2 = coord_type(0);
    if(center.x < tileLL.x)
    {
        d2 += (tileLL.x - center.x) * (tileLL.x - center.x);
    }
    else if(center.x > tileUR.x)
    {
        d2 += (center.x - tileUR.x) * (center.x - tileUR.x);
    }
    if(center.y < tileLL.y)
    {
        d2 += (tileLL.y - center.y) * (tileLL.y - center.y);
    }
    else if(center.y > tileUR.y)
    {
        d2 += (center.y - tileUR.y) * (center.y - tileUR.y);
    }
    if(center.z < tileLL.z)
    {
        d2 += (tileLL.z - center.z) * (tileLL.z - center.z);
    }
    else if(center.z > tileUR.z)
    {
        d2 += (center.z - tileUR.z) * (center.z - tileUR.z);
    }
    constexpr coord_type eps = std::numeric_limits<coord_type>::epsilon();
    return d2 <= radius * radius * (coord_type(1) + coord_type(64) * eps);
}

inline int GetBoxFaceAxis(size_t faceIdx)
{
    static const int axisMap[] = {2, 1, 0, 1, 0, 2};
    return axisMap[faceIdx % 6];
}

template <typename QueryDataType, typename PointT>
inline void ExpandPeriodicQueries(const std::vector<QueryDataType> &baseQueries, const std::array<bool, 3> &periodic, const PointT &ll, const PointT &ur, std::vector<QueryDataType> &expanded)
{
    PointT L = ur - ll;
    expanded.clear();
    expanded.reserve(baseQueries.size() * 8);
    for(const QueryDataType &baseQuery : baseQueries)
    {
        expanded.push_back(baseQuery);
        const int minSx = periodic[0] ? -1 : 0;
        const int maxSx = periodic[0] ? 1 : 0;
        const int minSy = periodic[1] ? -1 : 0;
        const int maxSy = periodic[1] ? 1 : 0;
        const int minSz = periodic[2] ? -1 : 0;
        const int maxSz = periodic[2] ? 1 : 0;
        for(int sx = minSx; sx <= maxSx; ++sx)
        {
            for(int sy = minSy; sy <= maxSy; ++sy)
            {
                for(int sz = minSz; sz <= maxSz; ++sz)
                {
                    if(sx == 0 and sy == 0 and sz == 0)
                    {
                        continue;
                    }
                    PointT translation(L.x * sx, L.y * sy, L.z * sz);
                    PointT tileLL = ll + translation;
                    PointT tileUR = ur + translation;
                    if(not SphereIntersectsAABB(baseQuery.center, baseQuery.radius, tileLL, tileUR))
                    {
                        continue;
                    }
                    QueryDataType periodicQuery = baseQuery;
                    periodicQuery.imageTranslation = translation;
                    periodicQuery.center = baseQuery.center - translation;
                    if constexpr(std::is_same_v<QueryDataType, BigRangeQueryData<PointT>>)
                    {
                        periodicQuery.originalPoint = baseQuery.originalPoint - translation;
                        periodicQuery.askOnlyClose = false;
                    }
                    expanded.push_back(periodicQuery);
                }
            }
        }
    }
}

//! \brief The box faces a sphere intersects
template <typename PointT>
void CheckToMirror(const Sphere<PointT> &sphere, const std::vector<Face3D<PointT>> &box, const std::vector<PointT> &normals, std::vector<size_t> &facesItCuts)
{
    facesItCuts.clear();
    for(size_t i = 0; i < box.size(); i++)
    {
        if(FaceSphereIntersections(box[i], sphere, normals[i]))
        {
            facesItCuts.push_back(i);
        }
    }
}

//! \brief The (face, point) pairs to mirror: each query's point across each box face its sphere cuts
template<typename QueryDataType, typename PointT>
std::vector<std::pair<size_t, size_t>> MirrorPoints(const std::vector<QueryDataType> &queries, const std::vector<Face3D<PointT>> &box, const std::vector<PointT> &normals)
{
    static_assert(std::is_convertible<QueryDataType*, RangeQueryData<PointT>*>::value, "MirrorPoints: QueryDataType must inherit 'RangeQueryData'");

    std::vector<std::pair<size_t, size_t>> mirroredPoints;
    std::vector<size_t> facesItCuts;
    for(const QueryDataType &query : queries)
    {
        Sphere<PointT> sphere(PointT(query.center), query.radius);
        CheckToMirror(sphere, box, normals, facesItCuts);
        for(const size_t &faceIdx : facesItCuts)
        {
            mirroredPoints.push_back(std::make_pair(faceIdx, query.pointIdx));
        }
    }
    return mirroredPoints;
}

//! \brief The mesh a ghost search builds: what the search asks of it, and the points it adds to it
template <typename PointT>
class GhostSearchMesh
{
public:
    virtual ~GhostSearchMesh() = default;

    //! \brief A point of the mesh (its cells' points first)
    virtual const PointT &Point(std::size_t index) const = 0;

    //! \brief A cell's point's index among all the rank's points
    virtual std::size_t AllPointIndex(std::size_t cell) const = 0;

    //! \brief How many of the rank's points this mesh can add (by index among all the rank's points)
    virtual std::size_t RankPointsNum(void) const = 0;

    //! \brief The current vertices of a cell
    virtual void CellVertices(std::size_t cell, std::vector<PointT> &vertices) = 0;

    //! \brief The distance from a cell's point to its farthest current vertex
    virtual double CellRadius(std::size_t cell) = 0;

    //! \brief Brings the current vertices of these cells at once, for the CellVertices calls that follow
    virtual void FetchVertices(const std::vector<std::size_t> &)
    {
    }

    //! \brief The search radius a cell starts its next build with
    virtual void SetCarriedRadius(std::size_t cell, double radius) = 0;

    //! \brief Adds points of the rank (index among all the rank's points, and the translation of a periodic image)
    virtual void AddRankPoints(const std::vector<std::pair<std::size_t, PointT>> &points) = 0;

    //! \brief Adds mirrors: points[i] mirrors cell sources[i].second across box face sources[i].first
    virtual void AddMirrors(const std::vector<PointT> &points, const std::vector<std::pair<std::size_t, std::size_t>> &sources) = 0;
};

//! \brief Which of a round's searches to answer from the rank's points
enum class LocalSearch
{
    All,
    Direct, // not periodic images
    Images
};

//! \brief A domain's ghost search: the radii it searches, what it brought and mirrored, and the current round
template <typename PointT>
class GhostSearch
{
public:
    static constexpr std::size_t MAX_POINTS_TO_GET = 64;
    static constexpr std::size_t PARTIAL_MAX_PEER_POINTS_TO_GET = 128;
    static constexpr std::size_t PARTIAL_MAX_REMOTE_POINTS_TO_GET = 2 * PARTIAL_MAX_PEER_POINTS_TO_GET;
    static constexpr std::size_t LOCAL_MAX_POINTS_TO_GET = 128;
    static constexpr double RADIUS_GROWTH = 1.35;
    static constexpr double CARRIED_RADIUS_FACTOR = 1.1;
    static constexpr double LARGE_RADIUS_SHRINK = 0.95;

    // `finder` searches the rank's points; `imageFinder`, for the box's periodic images
    GhostSearch(const RangeFinder<PointT> *finder, const RangeFinder<PointT> *imageFinder)
        : useBitset_(dynamic_cast<const FlatOctTreeFinder<PointT> *>(finder) != nullptr),
          useImageBitset_(dynamic_cast<const FlatOctTreeFinder<PointT> *>(imageFinder) != nullptr),
          finderPointCount_(finder != nullptr ? finder->size() : 0),
          imageFinderPointCount_(imageFinder != nullptr ? imageFinder->size() : 0),
        #ifdef MADVORO_WITH_MPI
            bigAgent(finder, nullptr, unusedSent, MPI_COMM_SELF), smallAgent(finder, nullptr, unusedSent, MPI_COMM_SELF), imageBigAgent(imageFinder, nullptr, unusedSent, MPI_COMM_SELF), imageSmallAgent(imageFinder, nullptr, unusedSent, MPI_COMM_SELF)
        #else // MADVORO_WITH_MPI
            bigAgent(finder), smallAgent(finder), imageBigAgent(imageFinder), imageSmallAgent(imageFinder)
        #endif // MADVORO_WITH_MPI
    {
    }

    GhostSearch(const GhostSearch &) = delete;
    GhostSearch &operator=(const GhostSearch &) = delete;

    //! \brief Starts a search for the cells `cells` lists (cell to index among all the rank's points), from their radii
    void Begin(const BuildDomain<PointT> &domain, const AllPointsMap &cells, std::size_t cellsNum, const std::vector<double> &radii, const std::vector<PointT> *cellPoints = nullptr)
    {
        this->box = domain.box;
        this->normals = domain.normals;
        this->periodic = domain.periodic;
        this->ll = domain.ll;
        this->ur = domain.ur;
        this->hasGeneratorPlane_ = domain.hasGeneratorPlane;
        this->generatorPlaneNormal_ = domain.generatorPlaneNormal;
        this->generatorPlaneOffset_ = domain.generatorPlaneOffset;
        this->smallPoints.clear();
        this->largePoints.clear();
        this->firstLargeIteration.clear();
        this->currentRadiuses.assign(cellsNum, RADIUS_UNINITIALIZED);
        this->ignorePoints = PeriodicIgnoreSets<PointT>();
        this->ignoreBitsets_ = std::array<DensePointBitset, NUM_IMAGE_CODES>();
        this->ignoreDirectCount_ = 0;
        if(this->useBitset_ and this->finderPointCount_ > 0)
        {
            this->ignoreBitsets_[ZERO_IMAGE_CODE].Reset(this->finderPointCount_);
        }
        if(this->hasGeneratorPlane_ and cellPoints != nullptr)
        {
            const double planeTol = 1e-12 * fastabs(this->ur - this->ll);
            for(std::size_t cell = 0; cell < cellsNum; ++cell)
            {
                const double dist = std::abs(ScalarProd((*cellPoints)[cell], this->generatorPlaneNormal_) - this->generatorPlaneOffset_);
                if(dist > planeTol)
                {
                    MadVoro::Exception::MadVoroException eo("BringGhostPointsToBuild: a generator is off the generator plane (SetGeneratorPlane)");
                    eo.addEntry("Cell", cell);
                    eo.addEntry("Point", (*cellPoints)[cell]);
                    eo.addEntry("Distance to plane", dist);
                    throw eo;
                }
            }
        }
        for(const std::pair<size_t, size_t> &indices : cells)
        {
            if(indices.first >= cellsNum)
            {
                std::cout << "Error: given point index " << indices.first << ", while built only with " << cellsNum << " points" << std::endl;
            }
            this->smallPoints.insert(indices.first);
            this->currentRadiuses[indices.first] = radii[indices.second];
            this->MarkBrought(indices.second);
        }
        this->mirrored.clear();
        if(not domain.alwaysMirroredFaces.empty())
        {
            for(const std::size_t &faceIdx : domain.alwaysMirroredFaces)
            {
                for(std::size_t cell = 0; cell < cellsNum; ++cell)
                {
                    this->mirrored.emplace(faceIdx, cell);
                }
            }
        }
        this->checkedVertices.clear();
        this->bigQueryPruned_.clear();
        this->mirroredThisRound_.clear();
        this->iterations = 0;
    }

    bool IsPartialBuild(const GhostSearchMesh<PointT> &mesh) const
    {
        return this->currentRadiuses.size() < mesh.RankPointsNum();
    }

    //! \brief 0-MPI local non-target pre-pass before Round 1: closes interior partial-build cells locally using
    //! rankFinder_ and inserts local non-target neighbors for boundary partial cells (tightening their Round-1
    //! search radius via the Voronoi circumsphere bound without erasing external cells) so they avoid
    //! unnecessary remote rounds and MAX_POINTS_TO_GET overflows.
    template <typename Reach = std::nullptr_t>
    void PrePassLocal(GhostSearchMesh<PointT> &mesh, const Reach *reachesOtherRanks = nullptr)
    {
        if(this->HasPeriodicBoundaries() or this->smallPoints.empty() or not this->CanFindLocalPoints(mesh.RankPointsNum()))
        {
            return;
        }
        const bool isPartialBuild = this->IsPartialBuild(mesh);
        std::vector<std::size_t> candidates(this->smallPoints.begin(), this->smallPoints.end());
        std::vector<std::size_t> nextCandidates;
        std::vector<SmallRangeQueryData<PointT>> localQueries;
        std::vector<std::pair<std::size_t, PointT>> found;
        constexpr int kMaxLocalPrePassIters = 4;
        constexpr double kPrePassTightenFactor = 2.001;
        for(int iter = 0; iter < kMaxLocalPrePassIters and not candidates.empty(); ++iter)
        {
            localQueries.clear();
            localQueries.reserve(candidates.size());
            for(const std::size_t cell : candidates)
            {
                const double radius = this->currentRadiuses[cell];
                if(radius <= 0)
                {
                    continue;
                }
                const PointT &point = mesh.Point(cell);
                SmallRangeQueryData<PointT> query;
                query.pointIdx = cell;
                query.center = {point.x, point.y, point.z};
                query.radius = radius;
                query.maxPointsToGet = LOCAL_MAX_POINTS_TO_GET + 1;
                if(not isPartialBuild)
                {
                    if(this->CutsAnyBoxFace(point, radius))
                    {
                        continue;
                    }
                    if constexpr(not std::is_same_v<Reach, std::nullptr_t>)
                    {
                        if(reachesOtherRanks != nullptr and reachesOtherRanks->ReachesOtherRanks(query))
                        {
                            continue;
                        }
                    }
                }
                localQueries.push_back(query);
            }
            if(localQueries.empty())
            {
                break;
            }
            const std::vector<std::vector<size_t>> answers = this->useBitset_
                ? this->smallAgent.selfBatchAnswerBitset(localQueries, this->ignoreBitsets_, this->finderPointCount_)
                : this->smallAgent.selfBatchAnswer(localQueries, this->ignorePoints);
            found.clear();
            for(size_t i = 0; i < answers.size(); ++i)
            {
                for(const size_t &pointIdxInAll : answers[i])
                {
                    if(this->useBitset_)
                    {
                        ++this->ignoreDirectCount_;
                    }
                    found.emplace_back(pointIdxInAll, localQueries[i].imageTranslation);
                }
            }
            if(not found.empty())
            {
                mesh.AddRankPoints(found);
            }
            nextCandidates.clear();
            for(size_t i = 0; i < localQueries.size(); ++i)
            {
                const std::size_t cell = localQueries[i].pointIdx;
                const bool truncated = (answers[i].size() > LOCAL_MAX_POINTS_TO_GET);
                const double maxRadius = this->CellMaxRadius(mesh, cell);
                if(isPartialBuild and maxRadius > 0.0 and std::isfinite(maxRadius))
                {
                    // Any subset of global generators gives an upper bound on the exact Voronoi radius,
                    // so min(currentRadiuses[cell], 2.001 * maxRadius) never under-estimates 2 * R_exact.
                    const double tightRadius = kPrePassTightenFactor * maxRadius;
                    if(std::isfinite(tightRadius) and tightRadius > 0.0 and tightRadius < this->currentRadiuses[cell])
                    {
                        this->currentRadiuses[cell] = tightRadius;
                    }
                }
                if(truncated)
                {
                    // Local search truncated: never declare finished; retry locally only if tightening shrank radius.
                    if(isPartialBuild and this->currentRadiuses[cell] < localQueries[i].radius)
                    {
                        nextCandidates.push_back(cell);
                    }
                    continue;
                }
                bool external = false;
                if(isPartialBuild)
                {
                    const PointT &point = mesh.Point(cell);
                    const double rCur = this->currentRadiuses[cell];
                    external = this->CutsAnyBoxFace(point, rCur);
                    if constexpr(not std::is_same_v<Reach, std::nullptr_t>)
                    {
                        if(not external and reachesOtherRanks != nullptr)
                        {
                            SmallRangeQueryData<PointT> checkQuery = localQueries[i];
                            checkQuery.radius = rCur;
                            external = reachesOtherRanks->ReachesOtherRanks(checkQuery);
                        }
                    }
                }
                if(external)
                {
                    // Reaches a box wall or another rank: keep in smallPoints for Round 1 (do not grow
                    // before remote/mirror neighbors arrive; local non-target neighbors are already inserted).
                    continue;
                }
                if(this->currentRadiuses[cell] >= 2 * maxRadius)
                {
                    mesh.SetCarriedRadius(cell, CARRIED_RADIUS_FACTOR * (2 * maxRadius));
                    this->smallPoints.erase(cell);
                }
                else
                {
                    this->currentRadiuses[cell] *= RADIUS_GROWTH;
                    nextCandidates.push_back(cell);
                }
            }
            candidates.swap(nextCandidates);
            if(not this->CanFindLocalPoints(mesh.RankPointsNum()))
            {
                break;
            }
        }
    }

    //! \brief Backward-compatible overload without wedge options
    void Begin(const std::vector<Face3D<PointT>> &boxFaces, const std::vector<PointT> &boxNormals, const std::array<bool, 3> &periodicAxes, const PointT &boxLL, const PointT &boxUR, const AllPointsMap &cells, std::size_t cellsNum, const std::vector<double> &radii)
    {
        BuildDomain<PointT> domain;
        domain.box = boxFaces;
        domain.normals = boxNormals;
        domain.periodic = periodicAxes;
        domain.ll = boxLL;
        domain.ur = boxUR;
        this->Begin(domain, cells, cellsNum, radii, nullptr);
    }

    //! \brief A round's searches and mirrors; returns whether it searches. `reachesOtherRanks` (or null) marks the searches other ranks answer
    template <typename Reach = std::nullptr_t>
    bool PrepareRound(GhostSearchMesh<PointT> &mesh, const Reach *reachesOtherRanks = nullptr)
    {
        this->iterations++;
        this->CreateQueries(mesh);
        this->mirroredPoints = MirrorPoints(this->smallQueries, this->box, this->normals);
        const std::vector<std::pair<size_t, size_t>> moreMirroredPoints = MirrorPoints(this->bigQueries, this->box, this->normals);
        this->mirroredPoints.insert(this->mirroredPoints.end(), moreMirroredPoints.begin(), moreMirroredPoints.end());
        if(this->HasPeriodicBoundaries())
        {
            // no mirrors across periodic faces; the searches also search the periodic images
            this->mirroredPoints.erase(std::remove_if(this->mirroredPoints.begin(), this->mirroredPoints.end(), [this](const std::pair<size_t, size_t> &mirror) { return this->IsPeriodicFace(mirror.first); }), this->mirroredPoints.end());
            std::vector<SmallRangeQueryData<PointT>> expandedSmallQueries;
            std::vector<BigRangeQueryData<PointT>> expandedBigQueries;
            ExpandPeriodicQueries(this->smallQueries, this->periodic, this->ll, this->ur, expandedSmallQueries);
            ExpandPeriodicQueries(this->bigQueries, this->periodic, this->ll, this->ur, expandedBigQueries);
            this->smallQueries = std::move(expandedSmallQueries);
            this->bigQueries = std::move(expandedBigQueries);
        }
        this->smallResults.clear();
        this->bigResults.clear();
        for(const SmallRangeQueryData<PointT> &query : this->smallQueries)
        {
            this->smallResults[query.pointIdx] = 0;
        }
        for(const BigRangeQueryData<PointT> &query : this->bigQueries)
        {
            this->bigResults[query.pointIdx] = 0;
        }
        this->remoteSmall.clear();
        this->remoteBig.clear();
        this->bigQueryPruned_.assign(this->bigQueries.size(), 0);
        this->mirroredThisRound_.clear();
        if constexpr(not std::is_same_v<Reach, std::nullptr_t>)
        {
            if(reachesOtherRanks != nullptr)
            {
                for(size_t j = 0; j < this->smallQueries.size(); ++j)
                {
                    if(reachesOtherRanks->ReachesOtherRanks(this->smallQueries[j]))
                    {
                        this->remoteSmall.push_back(j);
                    }
                }
                for(size_t j = 0; j < this->bigQueries.size(); ++j)
                {
                    if(reachesOtherRanks->ReachesOtherRanks(this->bigQueries[j]))
                    {
                        this->remoteBig.push_back(j);
                    }
                }
            }
        }
        return not this->NothingToSearch();
    }

    bool NothingToSearch(void) const
    {
        return this->smallQueries.empty() and this->bigQueries.empty();
    }

    const std::vector<SmallRangeQueryData<PointT>> &SmallQueries(void) const
    {
        return this->smallQueries;
    }

    const std::vector<BigRangeQueryData<PointT>> &BigQueries(void) const
    {
        return this->bigQueries;
    }

    //! \brief The searches other ranks answer (positions among the round's searches)
    const std::vector<size_t> &RemoteSmall(void) const
    {
        return this->remoteSmall;
    }

    const std::vector<size_t> &RemoteBig(void) const
    {
        return this->remoteBig;
    }

    //! \brief Whether a search in the rank's points (of `allPointsNum`) can still find a point
    bool CanFindLocalPoints(std::size_t allPointsNum) const
    {
        return this->useBitset_ ? (this->ignoreDirectCount_ < allPointsNum) : (this->ignorePoints[ZERO_IMAGE_CODE].size() < allPointsNum);
    }

    //! \brief Answers searches from the rank's points: what they found (index among all the rank's points, translation), small searches first
    std::vector<std::pair<std::size_t, PointT>> SearchLocally(LocalSearch which)
    {
        std::vector<std::pair<std::size_t, PointT>> found;
        if(which == LocalSearch::All)
        {
            this->Answer(this->smallQueries, this->smallAgent, this->smallResults, found, this->useBitset_, this->finderPointCount_);
            this->Answer(this->bigQueries, this->bigAgent, this->bigResults, found, this->useBitset_, this->finderPointCount_);
            return found;
        }
        const bool images = (which == LocalSearch::Images);
        std::vector<SmallRangeQueryData<PointT>> smallSelected;
        std::vector<BigRangeQueryData<PointT>> bigSelected;
        this->Select(images, smallSelected, bigSelected);
        if(images and smallSelected.empty() and bigSelected.empty())
        {
            return found;
        }
        const bool bitset = images ? this->useImageBitset_ : this->useBitset_;
        const std::size_t ptCount = images ? this->imageFinderPointCount_ : this->finderPointCount_;
        this->Answer(smallSelected, images ? this->imageSmallAgent : this->smallAgent, this->smallResults, found, bitset, ptCount);
        this->Answer(bigSelected, images ? this->imageBigAgent : this->bigAgent, this->bigResults, found, bitset, ptCount);
        return found;
    }

    //! \brief Checks (in debug builds) that searches in the rank's points find nothing (`All` or `Direct` ones)
    void CheckNothingLocally(LocalSearch which)
    {
        #ifndef NDEBUG
            std::vector<SmallRangeQueryData<PointT>> smallSelected = this->smallQueries;
            std::vector<BigRangeQueryData<PointT>> bigSelected = this->bigQueries;
            if(which != LocalSearch::All)
            {
                this->Select(false, smallSelected, bigSelected);
            }
            if(this->useBitset_)
            {
                std::array<DensePointBitset, NUM_IMAGE_CODES> ignoreCopy = this->ignoreBitsets_;
                for(const std::vector<size_t> &answer : this->smallAgent.selfBatchAnswerBitset(smallSelected, ignoreCopy, this->finderPointCount_))
                {
                    assert(answer.empty());
                }
                for(const std::vector<size_t> &answer : this->bigAgent.selfBatchAnswerBitset(bigSelected, ignoreCopy, this->finderPointCount_))
                {
                    assert(answer.empty());
                }
                return;
            }
            PeriodicIgnoreSets<PointT> ignoreCopy = this->ignorePoints;
            for(const std::vector<size_t> &answer : this->smallAgent.selfBatchAnswer(smallSelected, ignoreCopy))
            {
                assert(answer.empty());
            }
            for(const std::vector<size_t> &answer : this->bigAgent.selfBatchAnswer(bigSelected, ignoreCopy))
            {
                assert(answer.empty());
            }
        #else // NDEBUG
            (void)which;
        #endif // NDEBUG
    }

    //! \brief Records that remote BigRangeTalkAgent pruned at least one intersecting rank for `bigQueries[queryIndex]`
    void MarkBigQueryPruned(std::size_t queryIndex)
    {
        if(queryIndex < this->bigQueryPruned_.size())
        {
            this->bigQueryPruned_[queryIndex] = 1;
        }
    }

    //! \brief Counts points other ranks sent for a cell's searches
    void CountFound(bool big, std::size_t cell, std::size_t count)
    {
        (big ? this->bigResults : this->smallResults)[cell] += count;
    }

    //! \brief Records a remote SmallRange query's result for `cell`: full builds preserve exact total-sum
    //! semantics (0 ULP Global invariance); partial builds overflow iff any individual peer truncated
    //! (> PARTIAL_MAX_PEER_POINTS_TO_GET) or total remote points exceed PARTIAL_MAX_REMOTE_POINTS_TO_GET.
    void CountSmallRemote(std::size_t cell, std::size_t totalCount, std::size_t maxPeerCount, bool isPartial)
    {
        std::size_t &cellCount = this->smallResults[cell];
        if(not isPartial)
        {
            cellCount += totalCount;
            return;
        }
        if(maxPeerCount > PARTIAL_MAX_PEER_POINTS_TO_GET)
        {
            cellCount = std::max(cellCount, PARTIAL_MAX_REMOTE_POINTS_TO_GET + 1);
            return;
        }
        cellCount += totalCount;
    }

    //! \brief Points other ranks sent for one of this round's searches (indices among all the rank's points), kept for the round's end
    void AddRemoteAnswer(bool big, std::size_t query, std::vector<std::size_t> points)
    {
        this->remoteAnswers.push_back({big, query, std::move(points)});
    }

    //! \brief The points other ranks sent this round (big, then small searches'), counted
    std::array<std::vector<std::size_t>, 2> TakeRemoteAnswers(void)
    {
        std::array<std::vector<std::size_t>, 2> received;
        for(const RemoteAnswer &answer : this->remoteAnswers)
        {
            std::vector<std::size_t> &into = received[answer.big ? 0 : 1];
            into.insert(into.end(), answer.points.begin(), answer.points.end());
            if(answer.big)
            {
                this->CountFound(true, this->bigQueries[answer.query].pointIdx, answer.points.size());
            }
        }
        this->remoteAnswers.clear();
        return received;
    }

    //! \brief Records a point of the rank as brought; returns whether it was new
    bool MarkBrought(std::size_t pointIdxInAll)
    {
        if(this->useBitset_)
        {
            DensePointBitset &bs = this->ignoreBitsets_[ZERO_IMAGE_CODE];
            if(pointIdxInAll >= bs.Size())
            {
                bs.EnsureCapacity(pointIdxInAll + 1);
            }
            const bool added = bs.Insert(pointIdxInAll);
            if(added)
            {
                ++this->ignoreDirectCount_;
            }
            return added;
        }
        return this->ignorePoints[ZERO_IMAGE_CODE].insert(pointIdxInAll).second;
    }

    //! \brief The mirrors this round adds (each point once across each face), and the (face, point) each mirrors
    std::vector<PointT> NewMirrors(const GhostSearchMesh<PointT> &mesh, std::vector<std::pair<size_t, size_t>> &sources)
    {
        std::vector<PointT> newPoints;
        newPoints.reserve(this->mirroredPoints.size());
        sources.clear();
        for(const std::pair<size_t, size_t> &pairFacePoint : this->mirroredPoints)
        {
            if(this->mirrored.insert(pairFacePoint).second)
            {
                newPoints.push_back(MirrorPoint(this->box[pairFacePoint.first], mesh.Point(pairFacePoint.second)));
                sources.push_back(pairFacePoint);
                this->mirroredThisRound_.insert(pairFacePoint.second);
            }
        }
        return newPoints;
    }

    //! \brief Ends a round: the cells the next round searches for, and the radii carried to the next build
    void EndRound(GhostSearchMesh<PointT> &mesh)
    {
        this->lastRoundOverflows_ = 0;
        this->lastRoundGrowthSteps_ = 0;
        this->lastRoundFinishedPoints_ = 0;
        const std::size_t smallOverflowLimit = this->IsPartialBuild(mesh) ? PARTIAL_MAX_REMOTE_POINTS_TO_GET : MAX_POINTS_TO_GET;
        boost::container::flat_set<size_t> newSmallPoints, newLargePoints;
        for(const std::pair<size_t, size_t> &cellResult : this->smallResults)
        {
            const size_t &cell = cellResult.first;
            if(cellResult.second > smallOverflowLimit)
            {
                // too many points: search for this cell as large from the next round
                newLargePoints.insert(cell);
                this->firstLargeIteration[cell] = this->iterations + 1;
                mesh.SetCarriedRadius(cell, LARGE_RADIUS_SHRINK * this->currentRadiuses[cell]);
                ++this->lastRoundOverflows_;
            }
            else
            {
                const double maxRadius = this->CellMaxRadius(mesh, cell);
                if(this->currentRadiuses[cell] < 2 * maxRadius)
                {
                    this->currentRadiuses[cell] *= RADIUS_GROWTH;
                    newSmallPoints.insert(cell);
                    ++this->lastRoundGrowthSteps_;
                }
                else
                {
                    mesh.SetCarriedRadius(cell, CARRIED_RADIUS_FACTOR * (2 * maxRadius));
                    ++this->lastRoundFinishedPoints_;
                }
            }
        }
        boost::container::flat_set<size_t> prunedBigCells;
        for(size_t j = 0; j < this->bigQueries.size(); ++j)
        {
            const BigRangeQueryData<PointT> &query = this->bigQueries[j];
            const bool pruned = (j < this->bigQueryPruned_.size() and this->bigQueryPruned_[j] != 0);
            if(pruned)
            {
                prunedBigCells.insert(query.pointIdx);
            }
            else if(query.askOnlyClose and not this->hasGeneratorPlane_ and ImageCode(query.imageTranslation) == ZERO_IMAGE_CODE and
                    this->bigResults[query.pointIdx] == 0 and
                    this->mirroredThisRound_.find(query.pointIdx) == this->mirroredThisRound_.end())
            {
                // Every intersecting rank (base + periodic + local) returned 0 points and no new mirror was added,
                // so the 1-point BigRange cap did not truncate and this vertex ball is provably empty.
                this->checkedVertices.insert({query.center.x, query.center.y, query.center.z});
            }
        }
        for(const std::pair<size_t, size_t> &cellResult : this->bigResults)
        {
            const size_t cell = cellResult.first;
            const bool hadPruned = (prunedBigCells.find(cell) != prunedBigCells.end());
            const bool hadNewMirror = (this->mirroredThisRound_.find(cell) != this->mirroredThisRound_.end());
            // a large cell is done once every vertex ball was searched across all intersecting ranks and found nothing
            if(hadPruned or (cellResult.second > 0) or hadNewMirror)
            {
                newLargePoints.insert(cell);
            }
            else
            {
                ++this->lastRoundFinishedPoints_;
            }
        }
        this->smallPoints = std::move(newSmallPoints);
        this->largePoints = std::move(newLargePoints);
    }

    std::size_t LastRoundOverflows(void) const { return this->lastRoundOverflows_; }
    std::size_t LastRoundGrowthSteps(void) const { return this->lastRoundGrowthSteps_; }
    std::size_t LastRoundFinishedPoints(void) const { return this->lastRoundFinishedPoints_; }

    std::size_t Iterations(void) const
    {
        return this->iterations;
    }

    std::size_t SmallCount(void) const
    {
        return this->smallPoints.size();
    }

    std::size_t LargeCount(void) const
    {
        return this->largePoints.size();
    }

private:
    struct RemoteAnswer
    {
        bool big;
        std::size_t query;
        std::vector<std::size_t> points;
    };

    bool HasPeriodicBoundaries(void) const
    {
        return this->periodic[0] or this->periodic[1] or this->periodic[2];
    }

    bool IsPeriodicFace(size_t faceIdx) const
    {
        if(not this->HasPeriodicBoundaries() or faceIdx >= 6)
        {
            return false;
        }
        return this->periodic[GetBoxFaceAxis(faceIdx)];
    }

    void CreateQueries(GhostSearchMesh<PointT> &mesh)
    {
        this->smallQueries.clear();
        this->bigQueries.clear();
        if(this->iterations > 1 and not this->largePoints.empty())
        {
            // on its first round as large a cell asks only the close ranks (BigRangeTalkAgent gates pruning by fanout on partial builds)
            std::vector<std::pair<std::size_t, bool>> largeCells;
            largeCells.reserve(this->largePoints.size());
            for(const size_t &cell : this->largePoints)
            {
                largeCells.emplace_back(cell, this->iterations == this->firstLargeIteration.at(cell));
            }
            mesh.FetchVertices(std::vector<std::size_t>(this->largePoints.begin(), this->largePoints.end()));
            // a large cell is final once the ball around each of its vertices through its point holds no other point
            std::vector<std::array<double, 3>> searched;
            for(const auto &[cell, askOnlyClose] : largeCells)
            {
                const PointT &point = mesh.Point(cell);
                mesh.CellVertices(cell, this->vertices);
                for(const PointT &vertex : this->vertices)
                {
                    const std::array<double, 3> key = {vertex.x, vertex.y, vertex.z};
                    if(this->checkedVertices.count(key) != 0)
                    {
                        continue;
                    }
                    if(not askOnlyClose)
                    {
                        searched.push_back(key);
                    }
                    this->bigQueries.emplace_back();
                    BigRangeQueryData<PointT> &query = this->bigQueries.back();
                    query.pointIdx = cell;
                    if(this->hasGeneratorPlane_)
                    {
                        const double r3d = fastabs(vertex - point);
                        const PointT projected = vertex - (ScalarProd(vertex, this->generatorPlaneNormal_) - this->generatorPlaneOffset_) * this->generatorPlaneNormal_;
                        query.center = {projected.x, projected.y, projected.z};
                        query.radius = fastabs(projected - point) + 1e-6 * r3d;
                    }
                    else
                    {
                        query.center = {vertex.x, vertex.y, vertex.z};
                        query.radius = fastabs(vertex - point);
                    }
                    query.originalPoint = {point.x, point.y, point.z};
                    query.askOnlyClose = askOnlyClose;
                }
            }
            // (marked after all the cells: a vertex of several cells is asked about for each)
            this->checkedVertices.insert(searched.begin(), searched.end());
        }
        const std::size_t smallMaxPointsToGet =
            (this->IsPartialBuild(mesh) ? PARTIAL_MAX_PEER_POINTS_TO_GET : MAX_POINTS_TO_GET) + 1;
        for(const size_t &cell : this->smallPoints)
        {
            if(this->currentRadiuses[cell] <= 0)
            {
                MadVoro::Exception::MadVoroException eo("Radius for a certain point is <= 0 (in 'GhostSearch::PrepareRound')");
                eo.addEntry("Point Index", cell);
                eo.addEntry("Its radius", this->currentRadiuses[cell]);
                throw eo;
            }
            const PointT &point = mesh.Point(cell);
            this->smallQueries.emplace_back();
            SmallRangeQueryData<PointT> &query = this->smallQueries.back();
            query.pointIdx = cell;
            query.center = {point.x, point.y, point.z};
            query.radius = this->currentRadiuses[cell];
            query.maxPointsToGet = smallMaxPointsToGet;
        }
    }

    // the round's searches of periodic images (or not)
    void Select(bool images, std::vector<SmallRangeQueryData<PointT>> &smallSelected, std::vector<BigRangeQueryData<PointT>> &bigSelected) const
    {
        smallSelected.clear();
        bigSelected.clear();
        for(const SmallRangeQueryData<PointT> &query : this->smallQueries)
        {
            if((ImageCode(query.imageTranslation) != ZERO_IMAGE_CODE) == images)
            {
                smallSelected.push_back(query);
            }
        }
        for(const BigRangeQueryData<PointT> &query : this->bigQueries)
        {
            if((ImageCode(query.imageTranslation) != ZERO_IMAGE_CODE) == images)
            {
                bigSelected.push_back(query);
            }
        }
    }

    double CellMaxRadius(GhostSearchMesh<PointT> &mesh, std::size_t cell)
    {
        if(this->hasGeneratorPlane_)
        {
            double maxRadius = 0;
            const PointT &point = mesh.Point(cell);
            mesh.CellVertices(cell, this->vertices);
            for(const PointT &vertex : this->vertices)
            {
                const double r3d = fastabs(vertex - point);
                const PointT projected = vertex - (ScalarProd(vertex, this->generatorPlaneNormal_) - this->generatorPlaneOffset_) * this->generatorPlaneNormal_;
                maxRadius = std::max(maxRadius, fastabs(projected - point) + 1e-6 * r3d);
            }
            return maxRadius;
        }
        return mesh.CellRadius(cell);
    }

    bool CutsAnyBoxFace(const PointT &center, double radius) const
    {
        const Sphere<PointT> sphere(center, radius);
        for(size_t i = 0; i < this->box.size(); ++i)
        {
            if(FaceSphereIntersections(this->box[i], sphere, this->normals[i]))
            {
                return true;
            }
        }
        return false;
    }

    template <typename Query, typename Agent>
    void Answer(const std::vector<Query> &queries, Agent &agent, boost::container::flat_map<size_t, size_t> &results, std::vector<std::pair<std::size_t, PointT>> &found, bool bitset, std::size_t pointCount)
    {
        if(queries.empty())
        {
            return;
        }
        if constexpr(std::is_same_v<Query, SmallRangeQueryData<PointT>>)
        {
            // Decouple local non-target search from remote MAX_POINTS_TO_GET so partial-build boundary cells
            // collect all local neighbors without overflowing into remote BigRangeAgent, while still flagging
            // overflow if a genuinely oversized radius truncates at LOCAL_MAX_POINTS_TO_GET.
            std::vector<SmallRangeQueryData<PointT>> localQueries = queries;
            for(SmallRangeQueryData<PointT> &q : localQueries)
            {
                q.maxPointsToGet = LOCAL_MAX_POINTS_TO_GET + 1;
            }
            const std::vector<std::vector<size_t>> answers = bitset
                ? agent.selfBatchAnswerBitset(localQueries, this->ignoreBitsets_, pointCount)
                : agent.selfBatchAnswer(localQueries, this->ignorePoints);
            for(size_t i = 0; i < answers.size(); ++i)
            {
                const bool isDirect = (ImageCode(localQueries[i].imageTranslation) == ZERO_IMAGE_CODE);
                for(const size_t &pointIdxInAll : answers[i])
                {
                    if(bitset and isDirect)
                    {
                        ++this->ignoreDirectCount_;
                    }
                    found.emplace_back(pointIdxInAll, localQueries[i].imageTranslation);
                }
                if(answers[i].size() > LOCAL_MAX_POINTS_TO_GET)
                {
                    size_t &cellCount = results[localQueries[i].pointIdx];
                    cellCount = std::max(cellCount, std::max(MAX_POINTS_TO_GET, PARTIAL_MAX_REMOTE_POINTS_TO_GET) + 1);
                }
            }
            return;
        }
        const std::vector<std::vector<size_t>> answers = bitset
            ? agent.selfBatchAnswerBitset(queries, this->ignoreBitsets_, pointCount)
            : agent.selfBatchAnswer(queries, this->ignorePoints);
        for(size_t i = 0; i < answers.size(); ++i)
        {
            const bool isDirect = (ImageCode(queries[i].imageTranslation) == ZERO_IMAGE_CODE);
            for(const size_t &pointIdxInAll : answers[i])
            {
                if(bitset and isDirect)
                {
                    ++this->ignoreDirectCount_;
                }
                found.emplace_back(pointIdxInAll, queries[i].imageTranslation);
            }
            results[queries[i].pointIdx] += answers[i].size();
        }
    }

    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    std::array<bool, 3> periodic = {false, false, false};
    PointT ll, ur;
    bool hasGeneratorPlane_ = false;
    PointT generatorPlaneNormal_{};
    double generatorPlaneOffset_ = 0.0;
    bool useBitset_ = false;
    bool useImageBitset_ = false;
    std::size_t finderPointCount_ = 0;
    std::size_t imageFinderPointCount_ = 0;
    boost::container::flat_set<size_t> smallPoints, largePoints;
    boost::container::flat_map<size_t, size_t> firstLargeIteration;
    std::vector<double> currentRadiuses;
    PeriodicIgnoreSets<PointT> ignorePoints;
    std::array<DensePointBitset, NUM_IMAGE_CODES> ignoreBitsets_;
    std::size_t ignoreDirectCount_ = 0;
    std::size_t lastRoundOverflows_ = 0;
    std::size_t lastRoundGrowthSteps_ = 0;
    std::size_t lastRoundFinishedPoints_ = 0;
    std::set<std::pair<size_t, size_t>> mirrored;
    std::unordered_set<std::array<double, 3>, boost::hash<std::array<double, 3>>> checkedVertices; // the vertices whose balls were searched on every rank
    std::vector<PointT> vertices;
    size_t iterations = 0;
    // the current round
    std::vector<SmallRangeQueryData<PointT>> smallQueries;
    std::vector<BigRangeQueryData<PointT>> bigQueries;
    std::vector<std::pair<size_t, size_t>> mirroredPoints;
    boost::container::flat_map<size_t, size_t> smallResults, bigResults;
    std::vector<size_t> remoteSmall, remoteBig;
    std::vector<std::uint8_t> bigQueryPruned_;
    boost::container::flat_set<size_t> mirroredThisRound_;
    std::vector<RemoteAnswer> remoteAnswers;
    #ifdef MADVORO_WITH_MPI
        SentPointsContainer unusedSent; // (local searches send nothing)
    #endif // MADVORO_WITH_MPI
    BigRangeAgent<PointT> bigAgent;
    SmallRangeAgent<PointT> smallAgent;
    BigRangeAgent<PointT> imageBigAgent;
    SmallRangeAgent<PointT> imageSmallAgent;
};

} // namespace MadVoro

#endif // MADVORO_GHOSTS_GHOST_SEARCH_HPP
