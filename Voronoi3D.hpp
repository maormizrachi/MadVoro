/** \file Voronoi3D.hpp
   \brief A 3D Voronoi
   \author Elad Steinberg, Maor Mizrachi
*/
#ifndef VORONOI3D_HPP
#define VORONOI3D_HPP 1

#if  _MSC_VER
#define _USE_MATH_DEFINES
#endif // _MSC_VER

#include <algorithm>
#include <numeric>
#include <cfloat>
#include <stack>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <string>
#include <memory>
#include <functional>
#include <set>
#include <map>
#include <array>
#include <tuple>
#include <limits>
#include <unordered_set>
#include <type_traits>
#include <boost/container/flat_map.hpp>
#include <boost/container/flat_set.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/container/static_vector.hpp>
#include <boost/container/small_vector.hpp>

#ifdef USE_VCL_VECTORIZATION
  #include <vectorclass.h>
#endif // USE_VCL_VECTORIZATION

#ifdef MADVORO_WITH_MPI
  #include <mpi.h>
#endif // MADVORO_WITH_MPI

#include <optional>
#include <exception>
#include "VoronoiPayload.hpp"
#include "types.hpp"
#include "elementary/Face3D.hpp"
#include "delaunay/Delaunay3D.hpp"
#include "geometry/Intersections.hpp"
#include "geometry/Geometry.hpp"
#include "geometry/kernels/Circumcenter.hpp"
#include "geometry/kernels/MirrorCM.hpp"
#include "utils/Predicates3D.hpp"
#include <MeshDecomposer3D/hilbert/HilbertOrder3D.hpp>
#include "range/SmallRangeAgent.hpp"
#include "range/BigRangeAgent.hpp"
#include "subdomains/MergeSubdomains.hpp"
#include "subdomains/SubdomainSearch.hpp"
#include "utils/container_utils.hpp"
#include <spatial_ds/utils/BoundingBox.hpp>
#include "exception/MadVoroException.hpp"
#include "exception/InvalidArgumentException.hpp"
#include "elementary/PointOps.hpp"

#ifdef MADVORO_WITH_MPI
#include <mpi_utils/mpi_exchange.hpp>
#include <MeshDecomposer3D/kernels/Rectangle.hpp>
#include <MeshDecomposer3D/kernels/SameRectangle.hpp>
#endif

// finders
#include "range/finders/BruteForce.hpp"
#include "range/finders/RangeTreeFinder.hpp"
#include "range/finders/OctTreeFinder.hpp"
#include "range/finders/KDTreeFinder.hpp"
#include "range/finders/GroupRangeTreeFinder.hpp"

#ifdef MADVORO_WITH_MPI
  // env agents
  #include <MeshDecomposer3D/environment/hilbert/DistributedOctEnvAgent.hpp>
  #include <MeshDecomposer3D/environment/hilbert/HilbertTreeEnvAgent.hpp>
#endif // MADVORO_WITH_MPI

#ifdef MADVORO_WITH_MPI
  #include <MeshDecomposer3D/points_manager/HilbertPointsManager.hpp>
  #define INITIAL_SENDRECV_TAG 1105
#endif 

#ifdef TIMING
#define VORONOI_TIMING(name) (auto name = std::chrono::high_resolution_clock::now();)
#define VORONOI_REPORT_TIMING(caption,start,end) ({auto duration = std::chrono::duration<double>(end - start).count(); if(rank == 0) std::cout << "Time for " << caption << ": " << duration << " seconds" << std::endl;})
#else
#define VORONOI_TIMING(name) (void)0;
#define VORONOI_REPORT_TIMING(caption,start,end) (void)0;
#endif // TIMING

#ifndef START_TIMER_PREEMPTIVE
#define START_TIMER_PREEMPTIVE(msg) (void)0
#endif

namespace MadVoro {

using namespace MadVoro::fallback;

#define LARGE_POINTS_SHRINK_RADIUS_RATIO 0.95
#define RANGE_MAX_POINTS_TO_GET 15 // 15
#define RADIUSES_GROWING_FACTOR 1.1
#define RADIUS_UNINITIALIZED -1

template <typename PointT>
using PeriodicIgnoreSets = std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES>;

template <typename PointT>
inline typename PointT::coord_type WrapPeriodicScalar(typename PointT::coord_type x, typename PointT::coord_type lo, typename PointT::coord_type hi)
{
    typename PointT::coord_type L = hi - lo;
    typename PointT::coord_type r = std::fmod(x - lo, L);
    if(r < typename PointT::coord_type(0))
    {
        r += L;
    }
    typename PointT::coord_type y = lo + r;
    if(!(y < hi))
    {
        y = lo;
    }
    return y;
}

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
inline void ExpandPeriodicQueries(const std::vector<QueryDataType> &baseQueries,
                                  const std::array<bool, 3> &periodic,
                                  const PointT &ll,
                                  const PointT &ur,
                                  std::vector<QueryDataType> &expanded)
{
    PointT L = ur - ll;
    expanded.clear();
    expanded.reserve(baseQueries.size() * 8);
    for(const QueryDataType &baseQuery : baseQueries)
    {
        expanded.push_back(baseQuery);
        std::array<int, 3> shiftRanges[3] = {{0}, {0}, {0}};
        if(periodic[0])
        {
            shiftRanges[0] = {-1, 0, 1};
        }
        if(periodic[1])
        {
            shiftRanges[1] = {-1, 0, 1};
        }
        if(periodic[2])
        {
            shiftRanges[2] = {-1, 0, 1};
        }
        for(int sx : shiftRanges[0])
        {
            for(int sy : shiftRanges[1])
            {
                for(int sz : shiftRanges[2])
                {
                    if(sx == 0 && sy == 0 && sz == 0)
                    {
                        continue;
                    }
                    PointT translation(L.x * sx, L.y * sy, L.z * sz);
                    PointT tileLL = ll + translation;
                    PointT tileUR = ur + translation;
                    if(!SphereIntersectsAABB(baseQuery.center, baseQuery.radius, tileLL, tileUR))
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

typedef std::array<std::size_t, 4> b_array_4;
typedef std::array<std::size_t, 3> b_array_3;

namespace voronoi_detail
{
  //! \brief The loops of the points' order and search trees, on the host threads
  inline constexpr auto PointsParallelFor = [](size_t n, const auto &task) { VOLT::HostParallelFor("madvoro.build.points", n, task); };
  //! \brief The loops of the ghost rounds' searches: other ranks' points added to their tree, other ranks' searches answered
  inline constexpr auto GhostsParallelFor = [](size_t n, const auto &task) { VOLT::HostParallelFor("madvoro.build.ghosts", n, task); };

  #ifdef MADVORO_WITH_MPI
    //! \brief Other ranks' searches answered on the host threads too (each rank's on one), if MPI allows threads while
    //! the rank's own thread calls it
    template<typename BigAgent, typename SmallAgent>
    void AnswerSearchesOnThreads(const MPI_Comm &comm, BigAgent &bigRangeAgent, SmallAgent &smallRangeAgent)
    {
      int threadLevel;
      MPI_Query_thread(&threadLevel);
      if(threadLevel >= MPI_THREAD_FUNNELED)
      {
        bigRangeAgent.setParallelFor(GhostsParallelFor);
        smallRangeAgent.setParallelFor(GhostsParallelFor);
        return;
      }
      int rank;
      MPI_Comm_rank(comm, &rank);
      if(static bool warned = false; rank == 0 and not warned)
      {
        warned = true;
        std::cout << "MadVoro: MPI was initialized without threads (MPI_Init_thread with MPI_THREAD_FUNNELED or above), "
                     "so other ranks' searches are answered on one thread" << std::endl;
      }
    }
  #endif // MADVORO_WITH_MPI
} // namespace voronoi_detail

//! \brief A three dimensional voronoi tessellation
template <typename PointT>
class Voronoi3D
{
public:
  using Face_T = Face3D<PointT>;
  using Point_T = PointT;
  using IVec = IndexedVector<PointT>;

private:
  PointT ll_, ur_;
  std::size_t Norg_, bigtet_;

  std::set<int> set_temp_;
  std::stack<int> stack_temp_;

  /*! \brief Finds intersections for a single cell
    \param box Bounding faces
    \param point Point index
    \param sphere Bounding sphere
    \param intersecting_faces Result
    \param Rtemp TBA
    \param vtemp TBA
   */
  void FindIntersectionsSingle(vector<Face3D<PointT>> const& box, std::size_t point, Sphere<PointT> &sphere,
			       vector<size_t> &intersecting_faces, std::vector<double> &Rtemp, std::vector<PointT> &vtemp);

  std::size_t GetFirstPointToCheck(void)const;

  /*! \brief Get point to check
    \param point Point index
    \param checked Mast of checked points
    \param res Result
   */
  void GetPointToCheck(std::size_t point, vector<unsigned char> const& checked, vector<std::size_t> &res);
  
  //  void CalcCellCMVolume(std::size_t index);

  double GetRadius(const size_t &index) const;

  vector<std::pair<std::size_t, std::size_t> > SerialFindIntersections(bool first_run);

  vector<std::pair<std::size_t, std::size_t> > SerialFirstIntersections(void);

  double CalcTetraRadiusCenterHiPrecision(const size_t &index) const;

  vector<PointT> CreateBoundaryPoints(vector<std::pair<std::size_t, std::size_t> > const& to_duplicate,
					vector<vector<size_t> > &past_duplicate);
  void BuildVoronoi(std::vector<size_t> const& order);

  size_t SetPointTetras(void);

  void InitialBoxBuild(std::vector<Face3D<PointT>> &box, std::vector<PointT> &normals);

  void BringSelfGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                              BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                              PeriodicIgnoreSets<PointT> &selfIgnorePoints);

  void RecordEmptySelfAnswers(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                              BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                              const PeriodicIgnoreSets<PointT> &selfIgnorePoints);

  void BuildExtraTracked(const std::vector<PointT> &pts);

  PointT InferPeriodicTranslation(const PointT &p) const;

  bool IsPeriodicFace(size_t faceIdx) const;
    
  #ifdef MADVORO_WITH_MPI
    void BringGhostPointsToBuild(const MPI_Comm &comm);
  #else
    void BringGhostPointsToBuild();
  #endif // MADVORO_WITH_MPI

  std::pair<std::vector<SmallRangeQueryData<PointT>>, std::vector<BigRangeQueryData<PointT>>> CreateBatches(boost::container::flat_set<size_t> &smallPoints, boost::container::flat_set<size_t> &largePoints, const boost::container::flat_map<size_t, size_t> &firstLargeIteration, std::vector<double> &currentRadiuses, size_t iterations);

  std::pair<boost::container::flat_set<size_t>, boost::container::flat_set<size_t>>
    DetermineNextIterationPoints(size_t iterations,
                                  boost::container::flat_map<size_t, size_t> &firstLargeIteration,
                                  std::vector<double> &currentRadiuses,
                                  const boost::container::flat_map<size_t, size_t> &resultOfSmallPoints,
                                  const boost::container::flat_map<size_t, size_t> &resultOfBigPoints
                                );

  void UpdateRadiuses(const std::vector<PointT> &points);

  void UpdateCMs(void);

  void ShiftPeriodicImageCMs(void);
  
  void UpdateRangeFinder(void);

  void UpdatePointsTree(const std::vector<PointT> &activePoints);

  //! \brief An octree of the points pointOf(i), i in `indices` in that order (each kept with its i), built on the host threads
  template<typename PointOf>
  std::shared_ptr<OctTree<IVec>> BuildPointsTree(const std::vector<size_t> &indices, const PointOf &pointOf) const;
  
  #ifdef MADVORO_WITH_MPI
    std::vector<PointT> PrepareToBuildParallel(const std::vector<PointT> &allPoints, const std::vector<double> &allWeights, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing, bool suppressExchange);

    void ExchangeGhostVolumes(void);
    void FilterRealGhostPoints();
    void UpdateDuplicatedPoints(const std::vector<int> &sentProc, const std::vector<std::vector<size_t>> &sentPoints);
    void EnsureSymmetry(const std::vector<int> &sentProc, const std::vector<std::vector<int>> &recvProcLists);
    std::tuple<std::vector<PointT>, std::vector<std::vector<size_t>>, std::vector<std::vector<size_t>>> InitialGhostPointsExchange(const MPI_Comm &comm = MPI_COMM_WORLD) const;
    void InitialExchange(const std::vector<PointT> &points, std::vector<int> &sentProc, std::vector<std::vector<size_t>> &sentPoints, const MPI_Comm &comm = MPI_COMM_WORLD);
    void SetGhostArray(const std::vector<int> &recvProc, const std::vector<std::vector<size_t>> &recvPoints);  
    void BringRemoteGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                      BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                                      boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                      boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints);
  #endif // MADVORO_WITH_MPI

  Delaunay3D<PointT> del_;
  //vector<vector<std::size_t> > PointTetras_; // The tetras containing each point
  vector<tetra_vec > PointTetras_; // The tetras containing each point
  mutable vector<double> R_; // The radius of the sphere of each tetra
  mutable vector<PointT> tetra_centers_;
  // Voronoi Data
  //vector<vector<std::size_t> > FacesInCell_;
  vector<face_vec > FacesInCell_;
  std::vector<point_vec > PointsInFace_; // Right hand with regard to first neighbor
  //vector<vector<std::size_t> > PointsInFace_; // Right hand with regard to first neighbor
  vector<std::pair<std::size_t, std::size_t> > FaceNeighbors_;
  vector<PointT> all_CM;
  vector<PointT> CM_, Face_CM_; // center of masses
  vector<double> volume_; // volumes of each one of the tetrahedra
  vector<double> area_; // surface area of each one of the tetrahedra
  // Flat copies of the Delaunay and of the tessellation, from BuildVoronoi to UpdateCMs
  Geometry::FlatMesh flatMesh_;
  Geometry::FlatVoronoi flatVoronoi_;
  #ifdef MADVORO_WITH_MPI
  vector<int> sentprocs_;
  vector<vector<std::size_t>> sentpoints_; // if rank `i` is inside index `j` in `sentprocs_`, then the points in sentpoints_[j] are the points I sent to rank `i` in the initial points exchange in build
  vector<int> duplicatedprocs_; 
  vector<vector<std::size_t>> duplicated_points_;  // if rank `i` is inside index `j` in `duplicatedprocs_`, then Nghost_[j] includes all the points in `i`'s delaunay, which are actually mine
  vector<int> real_duplicated_proc;
  vector<vector<std::size_t>> real_duplicated_points; // indices of points which are a real ghost points
  vector<vector<std::size_t>> Nghost_; // if rank `i` is inside index `j` in `duplicatedprocs_`, then Nghost_[j] includes all the points in my delaunay, which are belongs, originally, to i
  vector<std::size_t> self_index_; // indexes of the points which are truely mine (inside the points list)
  #endif // MADVORO_WITH_MPI

  Voronoi3D();

public:
  Voronoi3D(Voronoi3D const &other);

private:
  std::array<PointT, 4> temp_points_;
  std::array<PointT, 5> temp_points2_;
  std::vector<Face3D<PointT>> box_faces_;
  std::array<bool, 3> periodic_ = {false, false, false};
  std::vector<PointT> periodicImageTranslation_;
  mutable std::vector<std::size_t> periodicImagePhysical_;

  std::shared_ptr<OctTree<IVec>> myPointsTree;
  std::shared_ptr<OctTree<IVec>> allMyPointsTree;
  // Thread subdomains (see BuildFromThreadSubdomains): their number (0 builds as one
  // domain), and their tessellations. A subdomain uses its rank's tree of all points
  // (sharedPointsTree_) instead of building one, and searches for the points of the
  // other subdomains with sharedRangeFinder_.
  size_t threadSubdomainCount_ = 0;
  SubdomainMeshes<PointT> threadSubdomains_;
  std::shared_ptr<OctTree<IVec>> sharedPointsTree_;
  std::shared_ptr<RangeFinder<PointT>> sharedRangeFinder_;
  // A thread subdomain's ghost search between its rounds
  struct SubdomainGhostSearch;
  std::shared_ptr<SubdomainGhostSearch> subdomainSearch_;
  bool reportedUnusedSubdomains_ = false;

  bool UsesThreadSubdomains(void) const;

  void ReportUnusedThreadSubdomains(void);

  void BuildFromThreadSubdomains(bool otherRanks, const std::vector<PointT> *knownGhosts = nullptr);

  bool IsThreadSubdomain(void) const { return this->sharedRangeFinder_ != nullptr; }

  // The parts of a thread subdomain's build (see BuildFromThreadSubdomains)
  void BeginSubdomain(const std::vector<PointT> &points, const std::vector<size_t> &indicesToBuild);

  bool PrepareSubdomainRound(void);

  void FinishSubdomainRound(const RankGhostPoints<PointT> &otherRankPoints);

  void EndSubdomain(void);

  // The parts of BuildPartially
  std::vector<PointT> PreparePartialBuild(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild);

  std::vector<size_t> BuildPartialDelaunay(const std::vector<PointT> &activePoints);

  void FinishPartialBuild(const std::vector<size_t> &order);
  #ifdef MADVORO_WITH_MPI
    std::shared_ptr<PointsManager<PointT, VoronoiPayload<PointT>>> pointsManager;
    std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> indexingToSave = std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>>();
  #endif // MADVORO_WITH_MPI

  std::shared_ptr<RangeFinder<PointT>> rangeFinder;
  std::vector<PointT> allMyPoints;
  std::vector<double> allPointsWeights;
  std::vector<double> radiuses;

  AllPointsMap indicesInAllMyPoints; // the indices of the points in `del_.points_`, in the list of all points


  template<typename T>
  void SyncPartialBuildData(std::vector<T> &partialBuildData, std::vector<T> &allBuildData) const;

  size_t buildGeneration_ = 0;

public:

  #ifdef MADVORO_WITH_MPI
    const std::vector<double> &GetPointsBuildWeights() const;
    
    const std::shared_ptr<EnvironmentAgent<PointT>> GetEnvironmentAgent() const;
    
    void SetKernel(const std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> &indexing = std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>>());
    

    std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> GetKernel() const;
    
    void SetBox(PointT const &ll, PointT const &ur, const std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> &newIndexing);
  #endif // MADVORO_WITH_MPI

  #ifdef MADVORO_WITH_MPI
    vector<int> &GetSentProcs(void);

    vector<vector<size_t>> &GetSentPoints(void);

    vector<size_t> &GetSelfIndex(void);
  #endif // MADVORO_WITH_MPI

  vector<PointT> &GetAllFaceCM(void);

  /*! \brief Calculates the centre of mass of a face
    \param index Face index
    \return Face centre of mass
   */
  const PointT &FaceCM(std::size_t index) const;

  /*! \brief class constructor
    \param ll Lower left
    \param ur Upper right
   */
  Voronoi3D(const PointT &ll, const PointT &ur);

  Voronoi3D(const std::vector<Face3D<PointT>> &box_faces);

  void BuildInitialize(size_t num_points);

  void Build(vector<PointT> const& points)
  {
    std::vector<size_t> indicesToBuild(points.size());
    std::iota(indicesToBuild.begin(), indicesToBuild.end(), 0);
    this->BuildPartially(points, indicesToBuild);
  }


  size_t GetBuildGeneration(void) const { return buildGeneration_; }

  /*! \brief Builds from `count` thread subdomains (see BuildFromThreadSubdomains); 0, the default, builds as one domain.
      So far only full builds without periodic boundaries use the subdomains (with BuildParallel, only on one rank). */
  void SetThreadSubdomains(size_t count) { threadSubdomainCount_ = count; }

  size_t GetThreadSubdomains(void) const { return threadSubdomainCount_; }

  void ReleaseMemory(void);

  /*! \brief Returns spare container capacity to the allocator.
      A rebuild on fewer points (after a load-balance repartition) leaves every
      container with the capacity of the largest mesh it ever held; the default
      conditional_shrink is compiled out, so call this after a rebuild. The mesh
      stays fully usable. */
  void ShrinkToFit(void);

  void BuildPartially(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild);

  void SetPeriodicBoundaries(bool x, bool y, bool z);

  std::array<bool, 3> GetPeriodicBoundaries() const;

  bool HasPeriodicBoundaries() const;

  void WrapPeriodicPoint(PointT &p) const;

  PointT WrapPeriodicPoint(const PointT &p) const;

  bool IsPeriodicImage(size_t delaunayIndex) const;

  const PointT &GetPeriodicImageTranslation(size_t delaunayIndex) const;

  size_t ResolvePeriodicImageIndex(size_t meshIndex) const;

  bool IsPointInCell(const PointT &point, size_t cellIndex, bool verbose = false) const;

  /*! \brief Like IsPointInCell, but returns the neighbor across the first violated face.
    \param point The point to test
    \param cellIndex The cell to test against (must be < Norg)
    \return (true, cellIndex) if inside; (false, neighborIndex) if a face was violated
   */
  std::pair<bool, size_t> FindViolatedFaceNeighbor(const PointT &point, size_t cellIndex) const;

#ifdef MADVORO_WITH_MPI

  void PreparePoints(const std::vector<PointT> &points, const std::vector<size_t> &mask);

  //! \brief Its exchanges' per-point work (the points' owners) runs on the host's threads, as the build's loops do
  inline void SetPointsManager(std::shared_ptr<PointsManager<PointT, VoronoiPayload<PointT>>> pointsManager)
  {
    if(pointsManager != nullptr)
      pointsManager->setParallelFor([](size_t n, const std::function<void(size_t)> &task) { VOLT::HostParallelFor("madvoro.build.points", n, task); });
    this->pointsManager = pointsManager;
  }

  inline std::shared_ptr<PointsManager<PointT, VoronoiPayload<PointT>>> GetPointsManager() const{return this->pointsManager;};

  void MockMesh(void);
  
  void SetLoadBalancer(std::shared_ptr<LoadBalancer<PointT>> loadBalancer);

  void PresetLoadBalancer(std::shared_ptr<LoadBalancer<PointT>> loadBalancer);
  
  void Rebalance(const std::vector<double> &weights);

  inline bool ShouldRebalance(const std::vector<double> &weights) const {return this->pointsManager->shouldRebalance(weights);}

  inline bool ShouldRebalance(void) const {return this->pointsManager->shouldRebalance();}
    
  inline std::shared_ptr<LoadBalancer<PointT>> GetLoadBalancer(void) {return this->pointsManager->getLoadBalancer();};

  inline const std::shared_ptr<LoadBalancer<PointT>> GetLoadBalancer(void) const {return this->pointsManager->getLoadBalancer();};

  std::vector<PointT> BuildPartiallyParallel(const std::vector<PointT> &allPoints, const std::vector<double> &allWeights, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing = false, bool suppressExchange = false);

  std::vector<PointT> BuildPartiallyParallel(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing = false, bool suppressExchange = false)
  {
    return this->BuildPartiallyParallel(allPoints, std::vector<double>(allPoints.size(), 1.0), indicesToBuild, suppressRebalancing, suppressExchange);
  }

  std::vector<PointT> BuildParallel(const std::vector<PointT> &points, const std::vector<double> &weights, bool suppressRebalancing = false, bool suppressExchange = false)
  {
    std::vector<size_t> indicesToBuild(points.size());
    std::iota(indicesToBuild.begin(), indicesToBuild.end(), 0);
    return this->BuildPartiallyParallel(points, weights, indicesToBuild, suppressRebalancing, suppressExchange);
  }

  std::vector<PointT> BuildParallel(const std::vector<PointT> &points, bool suppressRebalancing = false, bool suppressExchange = false)
  {
    return this->BuildParallel(points, std::vector<double>(points.size(), 1.0), suppressRebalancing, suppressExchange);
  }
  
  bool DidRebalance(void) const;

  bool CheckContinuityOfZone(void) const;
  
  bool PointInMyDomain(const PointT &point) const;

  int GetOwner(const PointT &point) const;

  void SetImbalanceTolerance(double tolerance);

#endif // MADVORO_WITH_MPI

  double GetMaxRadius(const size_t &index) const;

  double GetMinRadius(const size_t &index) const;

  size_t GetContainingCell(const PointT &point) const;

  std::size_t GetPointNo(void) const;

  /*! \brief Get mehs point position
    \param index Index
    \return Position of point
   */
  const PointT &GetMeshPoint(std::size_t index) const;

  /*! \brief Calculate face area
    \param index Face index
    \return Face area
   */
  double GetArea(std::size_t index) const;

  /*! \brief Get cell centre of mass
    \param index Point index
    \return Centre of mass
   */
  PointT const& GetCellCM(std::size_t index) const;

  std::size_t GetTotalFacesNumber(void) const;

  /*! \brief Get cell size
    \param index Point index
    \return Cell width
   */
  double GetWidth(std::size_t index) const;

  /*! \brief Get cell volume
    \param index Point index
    \return Cell volume
   */
  double GetVolume(std::size_t index) const;

  /*! \brief Get cell faces
    \param index Point index
    \return List of bounding faces
   */ 
  face_vec const& GetCellFaces(std::size_t index) const;
  
  vector<PointT>& accessMeshPoints(void);

  const vector<PointT>& getMeshPoints(void) const;

  const AllPointsMap &GetIndicesInAllPoints(void) const;

  const std::vector<PointT> &getAllPoints(void) const;

  std::vector<PointT> &getAllPoints(void);

  size_t GetAllPointsNo(void) const;

  /*! \brief Get neighbours
    \param index Point index
    \return List of indices of neighbouring points
   */
  vector<std::size_t> GetNeighbors(std::size_t index)const;

  /*! \brief Checs if a point is near a boundary
    \param index Point index
    \return True if point is near a boundary
   */
  bool NearBoundary(std::size_t index) const;

  /*! \brief Checks if a face is on the boundary
    \param index Face index
    \return True if the face is on the boundary
   */
  bool BoundaryFace(std::size_t index) const;

  #ifdef MADVORO_WITH_MPI
  vector<vector<std::size_t> >& GetDuplicatedPoints(void);

  vector<vector<std::size_t> >const& GetDuplicatedPoints(void)const;

    /*! \brief Get Duplicated processe
      \return List of duplicated points
    */
    vector<int> GetDuplicatedProcs(void)const;

  /*! \brief Get a list of parallel processes to which points have been sent
    \return List of process numbers
   */
  vector<int> GetSentProcs(void)const;

  /*! \brief List of point sent to parallel processes, partitioned by processor number
    \return List of list of indices
   */
  vector<vector<std::size_t> > const& GetSentPoints(void)const;

  /*! \brief Get indices of all real cells
    \return List of indices of all real cells
   */
  vector<std::size_t> const& GetSelfIndex(void) const;

  #endif // MADVORO_WITH_MPI
  std::size_t GetTotalPointNumber(void)const;

  vector<PointT> & GetAllCM(void);

  vector<PointT > GetAllCM(void)const;

  /*! \brief Get neighbours of neighbours
    \param result Result
    \param point Point index
   */
  void GetNeighborNeighbors(vector<std::size_t> &result, std::size_t point)const;

  /*! \brief Calculate normal vector to face
    \param faceindex Index of face
    \return Vector normal to face
   */
  PointT Normal(std::size_t faceindex)const;

  /*! \brief Checks if a point is a ghost
    \param index Index
    \return bool if the point is a ghost
   */
  bool IsGhostPoint(std::size_t index)const;

  /*! \brief Calculate the face velocity
    \param index Face index
    \param v0 Velocity of one neighbour
    \param v1 Velocity of second neighbour
    \return Face velocity
   */
  PointT CalcFaceVelocity(std::size_t index, PointT const& v0, PointT const& v1)const;

  vector<PointT>& GetFacePoints(void);

  vector<double>& GetAllArea(void);

  vector<PointT>const& GetFacePoints(void) const;

  //! \brief The flat Delaunay mesh of the last build (see geometry/FlatMesh.hpp)
  const Geometry::FlatMesh &GetFlatMesh(void) const { return flatMesh_; }

  //! \brief The flat tessellation of the last build (see geometry/FlatVoronoi.hpp)
  const Geometry::FlatVoronoi &GetFlatVoronoi(void) const { return flatVoronoi_; }

  vector<face_vec >& GetAllCellFaces(void);

  vector<face_vec >const& GetAllCellFaces(void) const;

  /*! \brief Get the points in face
    \param index Face index
    \return Indices of points in face
   */
  point_vec const& GetPointsInFace(std::size_t index) const;

  /*! \brief Get the neighbours across a face
    \param face_index Index of face
    \return Indices of neighbour across face
   */
  const std::pair<std::size_t, std::size_t> &GetFaceNeighbors(std::size_t face_index) const;

  #ifdef MADVORO_WITH_MPI
    /*! \brief Get the indices of ghost points
      \return List of list of ghost points
    */
    vector<vector<std::size_t> > const& GetGhostIndeces(void) const;

    /*! \brief Get the indices of ghost points
      \return List of list of ghost points
    */
    vector<vector<std::size_t> >& GetGhostIndeces(void);
  #endif // MADVORO_WITH_MPI

  void GetNeighbors(size_t index, vector<size_t> &res)const;

  /*! \brief Get the positions of opposite corners on the bounding box
    \return Pair of points on opposite corners
   */
  std::pair<PointT, PointT> GetBoxCoordinates(void)const;

  /*! \brief Build tessellation without a box
    \param points Mesh generating points
    \param ghosts Ghost points
    \param toduplicate Indices of points to be duplicated
   */
  void BuildNoBox(vector<PointT> const& points, vector<vector<PointT> > const& ghosts,vector<size_t> toduplicate);

  vector<double>& GetAllVolumes(void);

  vector<double> GetAllVolumes(void)const;

  /*! \brief Get all face neighbours
    \return List of pairs of indices to neighbours
   */
  std::vector<std::pair<size_t, size_t>> &GetAllFaceNeighbors(void);

  /*! \brief Get all face neighbours
    \return List of pairs of indices to neighbours
   */
  const std::vector<std::pair<size_t, size_t>> &GetAllFaceNeighbors(void) const;

  /*! \brief List all points in face
    \return List of all points in face
   */
  vector<point_vec > & GetAllPointsInFace(void);

  vector<point_vec > const& GetAllPointsInFace(void) const;

  /*! \brief Get the number of points
    \return The number of points
   */
  size_t& GetPointNo(void);

  /*! \brief Check whether a point is inside the computational domain
    \param index Index of point
    \return bool True if point is inside
   */
  bool IsPointOutsideBox(size_t index)const;

  bool IsPointOutsideBox(const PointT &point) const;

  /*! \brief Adjust position of the boundary
    \param ll Lower left corner
    \param ur Upper right corner
  */
  void SetBox(PointT const& ll, PointT const& ur);

  const std::vector<Face3D<PointT>> &GetBoxFaces(void) const {return this->box_faces_;}

  std::vector<Face3D<PointT>> GetBoxFaces(void) {return this->box_faces_;}

  std::vector<Face3D<PointT>>& ModifyBoxFaces(void) {return this->box_faces_;}
};

#ifdef MADVORO_WITH_MPI
#include <mpi_utils/mpi_alltoall.hpp>
#endif // MADVORO_WITH_MPI

template <typename PointT>
point_vec_v_t<PointT> VectorValues(std::vector<PointT> const& v, point_vec const& index)
{
    point_vec_v_t<PointT> res(index.size());
    for (size_t i = 0; i < index.size(); ++i)
        res[i] = v[index[i]];
    return res;
}


template <typename PointT>
bool PointInPoly(std::vector<Face3D<PointT>> const& faces, PointT const &point)
{
    std::size_t const N = faces.size();
    std::array<PointT, 4> vec;
    vec[3] = point;
    for (std::size_t i = 0; i < N; ++i)
    {
        vec[0] = faces[i].vertices[0];
        vec[1] = faces[i].vertices[1];
        vec[2] = faces[i].vertices[2];
        double const s = orient3d(vec);
        if (s > 0)
            return false;
    }
    return true;
}

namespace
{
#ifdef MADVORO_WITH_MPI
    void GetPastDuplicate(size_t point, vector<size_t> &res, vector<vector<size_t>> const &sorted_to_duplicate,
                                                vector<size_t> const &procs)
    {
        res.clear();
        for (size_t i = 0; i < procs.size(); ++i)
        {
            if (std::binary_search(sorted_to_duplicate[i].begin(), sorted_to_duplicate[i].end(), point))
                res.push_back(procs[i]);
        }
    }
#endif
    boost::multiprecision::cpp_dec_float_50 Calc33Det(std::array<boost::multiprecision::cpp_dec_float_50, 9> const &points)
    {
        return points[0] * (points[4] * points[8] - points[5] * points[7]) + points[1] * (points[5] * points[6] - points[3] * points[8]) + points[2] * (points[3] * points[7] - points[4] * points[6]);
    }
}

namespace
{
    bool ShouldCalcTetraRadius(Tetrahedron const &T, size_t Norg)
    {
        for (size_t i = 0; i < 4; ++i)
            if (T.points[i] < Norg)
                return true;
        return false;
    }

    template <typename PointT>
    void FirstCheckList(std::stack<std::size_t> &check_stack, vector<unsigned char> &future_check, size_t Norg,
                                            Delaunay3D<PointT> const &del, vector<tetra_vec> const &PointsInTetra)
    {
        //        check_stack.empty();
        future_check.resize(Norg, 0);
        size_t Ntetra = del.tetras_.size();
        vector<unsigned char> tetra_check(Ntetra, 0);

        for (size_t i = 0; i < Ntetra; ++i)
        {
            Tetrahedron const &tetra = del.tetras_[i];
            for (size_t j = 0; j < 4; ++j)
            {
                if (tetra.points[j] >= Norg)
                {
                    for (size_t k = 0; k < 4; ++k)
                    {
                        size_t tetcheck = tetra.points[k];
                        if (tetra.points[k] < Norg)
                        {
                            size_t ntet = PointsInTetra[tetcheck].size();
                            for (size_t z = 0; z < ntet; ++z)
                                tetra_check[PointsInTetra[tetcheck][z]] = 1;
                        }
                    }
                    break;
                }
            }
        }
        for (size_t i = 0; i < Ntetra; ++i)
        {
            if (tetra_check[i] == 1)
            {
                Tetrahedron const &tetra = del.tetras_[i];
                for (size_t j = 0; j < 4; ++j)
                {
                    if (tetra.points[j] < Norg)
                        future_check[tetra.points[j]] = 1;
                }
            }
        }
        for (size_t i = 0; i < Norg; ++i)
            if (future_check[i] == 1)
                check_stack.push(i);
    }

    template <typename PointT>
    vector<Face3D<PointT>> BuildBox(PointT const &ll, PointT const &ur)
    {
        double dx = ur.x - ll.x;
        double dy = ur.y - ll.y;
        double dz = ur.z - ll.z;
        vector<Face3D<PointT>> res(6);
        vector<PointT> points;
        points.push_back(ll);
        points.push_back(ll + PointT(dx, 0, 0));
        points.push_back(ll + PointT(dx, dy, 0));
        points.push_back(ll + PointT(0, dy, 0));
        points.push_back(ll + PointT(0, 0, dz));
        points.push_back(ll + PointT(dx, 0, dz));
        points.push_back(ll + PointT(dx, dy, dz));
        points.push_back(ll + PointT(0, dy, dz));
        points.push_back(ur);
        res[0].vertices.push_back(points[0]);
        res[0].vertices.push_back(points[1]);
        res[0].vertices.push_back(points[2]);
        res[0].vertices.push_back(points[3]);
        res[1].vertices.push_back(points[0]);
        res[1].vertices.push_back(points[4]);
        res[1].vertices.push_back(points[5]);
        res[1].vertices.push_back(points[1]);
        res[2].vertices.push_back(points[3]);
        res[2].vertices.push_back(points[7]);
        res[2].vertices.push_back(points[4]);
        res[2].vertices.push_back(points[0]);
        res[3].vertices.push_back(points[2]);
        res[3].vertices.push_back(points[6]);
        res[3].vertices.push_back(points[7]);
        res[3].vertices.push_back(points[3]);
        res[4].vertices.push_back(points[1]);
        res[4].vertices.push_back(points[5]);
        res[4].vertices.push_back(points[6]);
        res[4].vertices.push_back(points[2]);
        res[5].vertices.push_back(points[5]);
        res[5].vertices.push_back(points[4]);
        res[5].vertices.push_back(points[7]);
        res[5].vertices.push_back(points[6]);
        return res;
    }

#ifdef MADVORO_WITH_MPI
    template <typename PointT>
    vector<PointT> GetBoxNormals(PointT const &ll, PointT const &ur, vector<Face3D<PointT>> const& box_faces_)
    {
        const bool need_build = box_faces_.empty();
        const vector<Face3D<PointT>> built_faces = need_build ? BuildBox(ll, ur) : vector<Face3D<PointT>>();
        const vector<Face3D<PointT>> &faces = need_build ? built_faces : box_faces_;
        vector<PointT> res(faces.size());
        size_t N = res.size();
        for (size_t i = 0; i < N; ++i)
        {
            CrossProduct(faces[i].vertices[2] - faces[i].vertices[0], faces[i].vertices[1] - faces[i].vertices[0], res[i]);
            res[i] *= 1.0 /abs(res[i]);
        }
        return res;
    }

    template <typename PointT>
    size_t BoxIndex(vector<PointT> const &fnormals, const PointT &normal)
    {
        double max_angle = ScalarProd(fnormals[0], normal);
        size_t loc = 0;
        size_t N = fnormals.size();
        for (size_t i = 1; i < N; i++)
        {
            double temp = ScalarProd(fnormals[i], normal);
            if (temp > max_angle)
            {
                max_angle = temp;
                loc = i;
            }
        }
        return loc;
    }
#endif

    template <typename PointT>
    bool PointInDomain(PointT const &ll, PointT const &ur, PointT const &point)
    {
        if (point.x > ll.x && point.x < ur.x && point.y > ll.y && point.y < ur.y && point.z > ll.z && point.z < ur.z)
            return true;
        else
            return false;
    }

    template <typename PointT>
    PointT MirrorPoint(Face3D<PointT> const &face, PointT const &point)
    {
        PointT normal = CrossProduct(face.vertices[1] - face.vertices[0], face.vertices[2] - face.vertices[0]);
        normal = normal / abs(normal);
        return point - (2 * ScalarProd(point - face.vertices[0], normal)) * normal;
    }
}

template <typename PointT>
size_t Voronoi3D<PointT>::SetPointTetras(void)
{
    std::vector<Tetrahedron> &tetras = this->del_.tetras_;
    std::vector<std::pair<size_t, Tetrahedron>> &changed_tetras = this->del_.changed_tetras_;
    boost::container::flat_set<size_t> const &empty_tetras = this->del_.empty_tetras_;
    std::vector<size_t> &newTetras = this->del_.newTetras_;
    PointTetras_.resize(this->Norg_);
    ContainerOps::conditional_shrink(PointTetras_);
    // static vector<tetra_vec> tmpPointTetras;

    #ifdef USE_VCL_VECTORIZATION
        Vec4uq _Norg(this->Norg_);
    #endif // USE_VCL_VECTORIZATION

    size_t bigtet(0);
    bool has_good, has_big;
    // change empty tetras to be not relevant
    for (boost::container::flat_set<size_t>::const_iterator it = empty_tetras.begin(); it != empty_tetras.end(); ++it)
    {
        Tetrahedron &tetra = tetras[*it];
        for (size_t i = 0; i < 4; ++i)
        {
            if(tetra.points[i] < this->Norg_)
            {
                tetra_vec &points_tetras = PointTetras_[tetra.points[i]];
                auto it2 = std::find(points_tetras.begin(), points_tetras.end(), *it);
                if(it2 != points_tetras.end()) {
                    *it2 = points_tetras.back();
                    points_tetras.pop_back();
                }
            }
            tetras[*it].points[i] = std::numeric_limits<std::size_t>::max();
            tetras[*it].neighbors[i] = std::numeric_limits<std::size_t>::max();
        }
    }

    for (const std::pair<size_t, Tetrahedron> &tetraInfo : changed_tetras)
    {
        const size_t &tetraIndex = tetraInfo.first;
        const Tetrahedron &tetra = tetraInfo.second;

        for (size_t i = 0; i < 4; ++i)
        {
            if(tetra.points[i] < this->Norg_)
            {
                tetra_vec &points_tetras = PointTetras_[tetra.points[i]];
                auto it2 = std::find(points_tetras.begin(), points_tetras.end(), tetraIndex);
                if(it2 != points_tetras.end())
                {
                    *it2 = points_tetras.back();
                    points_tetras.pop_back();
                }
            }
        }
    }

    size_t counter = 0;

    // std::sort(newTetras.begin(), newTetras.end());
    // auto it = std::unique(newTetras.begin(), newTetras.end());
    // newTetras.resize(std::distance(newTetras.begin(), it));
    // size_t redundentNum = Ntetra - newTetras.size();
    // #ifdef MADVORO_WITH_MPI
    //     int rank;
    //     MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    //     MPI_Allreduce(MPI_IN_PLACE, &redundentNum, 1, MPI_UNSIGNED_LONG, MPI_MAX, MPI_COMM_WORLD);
    //     if(rank == 0)
    //     {
    //         std::cout << "Redundent number max: " << redundentNum << std::endl;
    //     }
    // #endif // MADVORO_WITH_MPI
    
    // for (size_t i = 0; i < Ntetra; ++i)
    for(size_t i : newTetras)
    {
        Tetrahedron &tet = tetras[i];
        this->R_[i] = RADIUS_UNINITIALIZED;

        if(not tet.newTetra)
        {
            continue;
        }
        assert(tet.newTetra);
        tet.newTetra = false;

        has_good = false;
        has_big = false;
        counter++;

        #ifdef USE_VCL_VECTORIZATION
            Vec4uq _points(tet.points[0], tet.points[1], tet.points[2], tet.points[3]);
            Vec4qb cmp = (_points < _Norg);
        #endif // USE_VCL_VECTORIZATION
        
        for(int j = 0; j < 4; ++j)
        {
        #ifdef USE_VCL_VECTORIZATION
            if(cmp[j])
        #else // USE_VCL_VECTORIZATION
            if(tet.points[j] < Norg_)
        #endif // USE_VCL_VECTORIZATION
            {
                has_good = true;
                PointTetras_[tet.points[j]].push_back(i);
            }
            else
            {
                has_big = true;
            }
        }
        if(has_big and has_good)
        {
            bigtet = i;
        }
    }

    changed_tetras.clear();
    newTetras.clear();

    // std::cout << "Tetra counter: " << counter << " / " << Ntetra << std::endl;
    return bigtet;
}

template <typename PointT>
Voronoi3D<PointT>::Voronoi3D(std::vector<Face3D<PointT>> const& box_faces) : Voronoi3D<PointT>()
{
    this->box_faces_ = box_faces;
    size_t const Nfaces = box_faces.size();
    if(Nfaces < 4)
        throw MadVoro::Exception::MadVoroException("Zero face vector in Voronoi3D constructor");
    ll_ = box_faces[0].vertices[0];
    ur_ = ll_;
    for(size_t i = 0; i < Nfaces; ++i)
    {
        size_t const Nvertices = box_faces[i].vertices.size();
        for(size_t j = 0; j < Nvertices; ++j)
        {
            ll_.x = std::min(ll_.x, box_faces[i].vertices[j].x);
            ll_.y = std::min(ll_.y, box_faces[i].vertices[j].y);
            ll_.z = std::min(ll_.z, box_faces[i].vertices[j].z);
            ur_.x = std::max(ur_.x, box_faces[i].vertices[j].x);
            ur_.y = std::max(ur_.y, box_faces[i].vertices[j].y);
            ur_.z = std::max(ur_.z, box_faces[i].vertices[j].z);
        }
    }
}

template <typename PointT>
Voronoi3D<PointT>::Voronoi3D(PointT const &ll, PointT const &ur) : ll_(ll), ur_(ur), Norg_(0), bigtet_(0), set_temp_(std::set<int>()), stack_temp_(std::stack<int>()),
                                                              del_(Delaunay3D<PointT>()), PointTetras_(vector<tetra_vec>()), R_(vector<double>()), tetra_centers_(vector<PointT>()),
                                                              FacesInCell_(vector<face_vec>()),
                                                              PointsInFace_(vector<point_vec>()),
                                                              FaceNeighbors_(vector<std::pair<std::size_t, std::size_t>>()),
                                                              CM_(vector<PointT>()), Face_CM_(vector<PointT>()),
                                                              volume_(vector<double>()), area_(vector<double>()), 
                                                              #ifdef MADVORO_WITH_MPI
                                                                sentprocs_(vector<int>()), sentpoints_(vector<vector<std::size_t>>()),  duplicatedprocs_(vector<int>()), 
                                                                duplicated_points_(vector<vector<std::size_t>>()), Nghost_(vector<vector<std::size_t>>()), self_index_(vector<std::size_t>()), 
                                                              #endif // MADVORO_WITH_MPI
                                                              temp_points_(std::array<PointT, 4>()), temp_points2_(std::array<PointT, 5>()), box_faces_(std::vector<Face3D<PointT>>()),
                                                              #ifdef MADVORO_WITH_MPI
                                                                pointsManager(nullptr),
                                                                allMyPoints(), 
                                                              #endif // MADVORO_WITH_MPI
                                                              indicesInAllMyPoints()
{
    this->box_faces_ = BuildBox(this->ll_, this->ur_);
    #ifdef MADVORO_WITH_MPI
        // initialize points manager
        this->SetPointsManager(std::make_shared<HilbertPointsManager<PointT, VoronoiPayload<PointT>>>(this->ll_, this->ur_));
    #endif // MADVORO_WITH_MPI
}

template <typename PointT>
Voronoi3D<PointT>::Voronoi3D() : Voronoi3D<PointT>(PointT(), PointT())
{}

template <typename PointT>
vector<PointT> Voronoi3D<PointT>::CreateBoundaryPoints(vector<std::pair<std::size_t, std::size_t>> const &to_duplicate,
                                                 vector<vector<size_t>> &past_duplicate)
{
    size_t Ncheck = to_duplicate.size();
    vector<std::pair<std::size_t, std::size_t>> to_add;
    to_add.reserve(Ncheck);
    const bool need_build = box_faces_.empty();
    const vector<Face3D<PointT>> built_box = need_build ? BuildBox(ll_, ur_) : vector<Face3D<PointT>>();
    const vector<Face3D<PointT>> &faces = need_build ? built_box : box_faces_;
    vector<PointT> res;
    bool first_time = past_duplicate.empty();
    if (first_time)
        past_duplicate.resize(faces.size());
    for (std::size_t i = 0; i < Ncheck; ++i)
    {
        if (first_time || !std::binary_search(past_duplicate[to_duplicate[i].first].begin(),
                                                                                    past_duplicate[to_duplicate[i].first].end(), to_duplicate[i].second))
        {
            res.push_back(MirrorPoint(faces[to_duplicate[i].first], del_.points_[to_duplicate[i].second]));
            to_add.push_back(to_duplicate[i]);
        }
    }
    for (size_t i = 0; i < to_add.size(); ++i)
        past_duplicate[to_add[i].first].push_back(to_add[i].second);
    for (size_t i = 0; i < past_duplicate.size(); ++i)
        std::sort(past_duplicate[i].begin(), past_duplicate[i].end());
    return res;
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    vector<vector<std::size_t>> const &Voronoi3D<PointT>::GetGhostIndeces(void) const
    {
        return Nghost_;
    }
#endif // MADVORO_WITH_MPI

/**
 * gets a point index, and returns the maximal radius of the tetrahedra containing that point.
 * @param index the index of the point (within the points list)
*/
template <typename PointT>
double Voronoi3D<PointT>::GetMaxRadius(const size_t &index) const
{
    std::size_t N = PointTetras_[index].size();
    double res = 0;
    #if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
    #pragma ivdep
    #endif
    for(std::size_t i = 0; i < N; ++i)
    {
        res = std::max(res, GetRadius(PointTetras_[index][i]));
    }
    return res;
}

/**
 * gets a point index, and returns the minimal radius of the tetrahedra containing that point.
 * @param index the index of the point (within the points list)
*/
template <typename PointT>
double Voronoi3D<PointT>::GetMinRadius(const size_t &index) const
{
    std::size_t N = PointTetras_[index].size();
    double res = std::numeric_limits<double>::max();
    #if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
    #pragma ivdep
    #endif
    for(std::size_t i = 0; i < N; ++i)
    {
        res = std::min(res, GetRadius(PointTetras_[index][i]));
    }
    return res;
}

/**
 * if the initial box does not exist, builds its faces according to the leftmost and rightmost points.
 * If it does, does not build the faces again.
 * @return the normals to the faces
*/
template <typename PointT>
void Voronoi3D<PointT>::InitialBoxBuild(std::vector<Face3D<PointT>> &box, std::vector<PointT> &normals)
{
    box = box_faces_.empty() ? BuildBox(this->ll_, this->ur_) : this->box_faces_;
    size_t Nfaces = box.size();
    normals.resize(Nfaces);

    // calculates the normals for each one of the box's faces
    for (size_t i = 0; i < Nfaces; ++i)
    {
        normals[i] = CrossProduct(box[i].vertices[1] - box[i].vertices[0], box[i].vertices[2] - box[i].vertices[0]);
        normals[i] *= (1.0 / fastsqrt(ScalarProd(normals[i], normals[i])));
    }
}

/**
 * \author Maor Mizrachi
 * \brief Initializes internal data structures, for the voronoi build
*/
template <typename PointT>
void Voronoi3D<PointT>::BuildInitialize(size_t num_points)
{
    ++buildGeneration_;
    this->periodicImagePhysical_.clear();
    // assert(num_points > 0);
    // Clear data
    PointTetras_.clear();
    R_.clear();
    if(num_points > 0) R_.reserve(num_points * 11);
    del_.Clean();
    if(this->UsesThreadSubdomains())
    {
        // The merge of the subdomains overwrites every element of these: keep them (and the
        // memory of their face and vertex lists) for it instead of destroying them
        SubdomainMerge<PointT> &storage = this->threadSubdomains_.storage;
        storage.cellFaces = std::move(FacesInCell_);
        storage.faceNeighbors = std::move(FaceNeighbors_);
        storage.faceVertices = std::move(PointsInFace_);
        storage.faceArea = std::move(area_);
        storage.faceCM = std::move(Face_CM_);
        storage.vertices = std::move(tetra_centers_);
        storage.volume = std::move(volume_);
        storage.CM = std::move(CM_);
    }
    else if(num_points > 0)
    {
        tetra_centers_.reserve(num_points * 11);
    }
    tetra_centers_.clear();
    // Voronoi Data
    FacesInCell_.clear();
    PointsInFace_.clear();
    FaceNeighbors_.clear();
    CM_.clear();
    Face_CM_.clear();
    volume_.clear();
    area_.clear();
    flatMesh_ = Geometry::FlatMesh();
    flatVoronoi_ = Geometry::FlatVoronoi();
    Norg_ = num_points;
    #ifdef MADVORO_WITH_MPI
        duplicatedprocs_.clear();
        duplicated_points_.clear();
        Nghost_.clear();
    #endif // MADVORO_WITH_MPI
}

template <typename PointT>
template <typename PointOf>
std::shared_ptr<OctTree<typename Voronoi3D<PointT>::IVec>> Voronoi3D<PointT>::BuildPointsTree(const std::vector<size_t> &indices, const PointOf &pointOf) const
{
    // A tree does not depend on the order of insertion; along a Hilbert curve, consecutive points go to the same part
    std::vector<IVec> values(indices.size());
    voronoi_detail::PointsParallelFor(indices.size(), [&](size_t k)
    {
        const PointT &point = pointOf(indices[k]);
        values[k] = IVec(point.x, point.y, point.z, indices[k]);
    });
    const PointT width = this->ur_ - this->ll_;
    const std::shared_ptr<OctTree<IVec>> tree = std::make_shared<OctTree<IVec>>(IVec(this->ll_ - width * 0.00001, std::numeric_limits<size_t>::max()),
                                                                              IVec(this->ur_ + width * 0.00001, std::numeric_limits<size_t>::max()));
    tree->insertParallel(values, voronoi_detail::PointsParallelFor);
    return tree;
}

#ifdef MADVORO_WITH_MPI
    #ifdef VORONOI_DEBUG
    namespace
    {
        template<typename T>
        void reportDuplications(const std::vector<T> &vector)
        {
            for(size_t i = 0; i < vector.size(); i++)
            {
                for(size_t j = 0; j < vector.size(); j++)
                {
                    if(i == j) continue;
                    if(vector[i] == vector[j])
                    {
                        std::cout << "duplication found in indices " << i << " and " << j << ": " << vector[i] << std::endl;
                        MPI_Abort(MPI_COMM_WORLD, 2050);
                    }
                }
            }
        }
    }
    #endif // VORONOI_DEBUG

/**
 * \author Maor Mizrachi
 * \brief Checks if a certain point is under my responsibility
*/
template <typename PointT>
bool Voronoi3D<PointT>::PointInMyDomain(const PointT &point) const
{
    size_t containingCell = this->GetContainingCell(point);
    return this->IsPointInCell(point, containingCell);
}

template <typename PointT>
inline int Voronoi3D<PointT>::GetOwner(const PointT &point) const
{
    PointT q = point;
    this->WrapPeriodicPoint(q);
    return this->pointsManager->getEnvironmentAgent()->getOwner(q);
}

template <typename PointT>
inline void Voronoi3D<PointT>::SetImbalanceTolerance(double tolerance)
{
    this->pointsManager->setImbalanceTolerance(tolerance);
}

template <typename PointT>
std::tuple<std::vector<PointT>, std::vector<std::vector<size_t>>, std::vector<std::vector<size_t>>>
    Voronoi3D<PointT>::InitialGhostPointsExchange(const MPI_Comm &comm) const
{
    int size;
    MPI_Comm_size(comm, &size);

    std::vector<std::vector<PointT>> sentPoints(size);
    std::vector<std::vector<size_t>> sentPointsIndices(size);

    
    for(int _rank = 0; _rank < size; _rank++)
    {
        size_t rankIndex = std::distance(this->real_duplicated_proc.begin(), std::find(this->real_duplicated_proc.begin(), this->real_duplicated_proc.end(), _rank));
        if(rankIndex != this->real_duplicated_proc.size())
        {
            // found
            std::vector<size_t> &sentIndices = sentPointsIndices[_rank];
            std::vector<PointT> &pointsToSend = sentPoints[_rank];

            // rank _rank is duplicated
            for(size_t pointIdx : this->real_duplicated_points[rankIndex])
            {
                if(pointIdx < this->Norg_)
                {
                    sentIndices.push_back(pointIdx);
                    pointsToSend.push_back(this->allMyPoints[pointIdx]);
                }
            }
        }
    }

    bool hasAnythingToSend = false;
    for(int _rank = 0; _rank < size && !hasAnythingToSend; _rank++)
        hasAnythingToSend = !sentPoints[_rank].empty();

    int globalHasData = 0;
    int localHasData = hasAnythingToSend ? 1 : 0;
    MPI_Allreduce(&localHasData, &globalHasData, 1, MPI_INT, MPI_MAX, comm);

    if(globalHasData == 0)
    {
        return std::tuple(std::vector<PointT>{},
                          sentPointsIndices,
                          std::vector<std::vector<size_t>>(size));
    }

    std::vector<std::vector<PointT>> recvPoints = MPI_Exchange_all_to_all_sparse(sentPoints, comm);

    std::vector<PointT> ghostPoints;
    std::vector<std::vector<size_t>> recvPointsIndices(size);
    size_t totalSize = 0;

    for(int _rank = 0; _rank < size; _rank++)
    {
        std::vector<PointT> &receivedFromRank = recvPoints[_rank];
        std::vector<size_t> &receivedIndices = recvPointsIndices[_rank];
        size_t receiving = receivedFromRank.size();
        for(size_t i = 0; i < receiving; i++)
        {
            receivedIndices.push_back(totalSize);
            totalSize++;
        }
        ghostPoints.insert(ghostPoints.end(), receivedFromRank.begin(), receivedFromRank.end());
    }

    return std::tuple(ghostPoints, sentPointsIndices, recvPointsIndices);
}

template <typename PointT>
void Voronoi3D<PointT>::FilterRealGhostPoints()
{
    this->real_duplicated_proc.clear();
    this->real_duplicated_points.clear();

    // std::vector<bool> isNecessaryRecvPoint(this->del_.points_.size(), false);
    // for(size_t pointIdx = 0; pointIdx < this->Norg_; pointIdx++)
    // {
    //     for(const size_t &neighborIdx : this->GetNeighbors(pointIdx))
    //     {
    //         isNecessaryRecvPoint[neighborIdx] = true;
    //     }
    // }

    // auto ifRecvCopyLambda = [&isNecessaryRecvPoint](const size_t &ghostPointIdx){return isNecessaryRecvPoint[ghostPointIdx];};

    std::vector<size_t> neighbor_buf;
    std::vector<size_t> newSend;
    for(size_t i = 0; i < this->duplicatedprocs_.size(); i++)
    {
        int _rank = this->duplicatedprocs_[i];
        this->real_duplicated_proc.push_back(_rank);
        newSend.clear();
        // check for any original sent point, if it has neighbors that belong to rank `_rank`. If yes, the point is necessary to be sent
        for(const size_t &pointIdxInBuild : this->duplicated_points_[i])
        {
            if(pointIdxInBuild >= this->Norg_)
            {
                // point was not participating in the last built
                continue;
            }
            bool foundNeighbor = false;
            this->GetNeighbors(pointIdxInBuild, neighbor_buf);
            for(const size_t &neighborIdx : neighbor_buf)
            {
                if(std::find(this->Nghost_[i].cbegin(), this->Nghost_[i].cend(), neighborIdx) != this->Nghost_[i].cend())
                {
                    // found a neighbor of `pointIdx` which is a ghost point of mine
                    foundNeighbor = true;
                    break;
                }
            }
            if(foundNeighbor)
            {
                size_t pointIdxInAll = this->indicesInAllMyPoints[pointIdxInBuild];
                newSend.push_back(pointIdxInAll);
            }
        }
        this->real_duplicated_points.emplace_back(newSend);
    }
}

/**
 * \author Maor Mizrachi
 * \brief Updates the duplicated points array
*/
template <typename PointT>
void Voronoi3D<PointT>::UpdateDuplicatedPoints(const std::vector<int> &sentProc, const std::vector<std::vector<size_t>> &sentPoints)
{
    for(size_t i = 0; i < sentProc.size(); i++)
    {
      int _rank = sentProc[i];
      size_t rankIdx = std::find(this->duplicatedprocs_.begin(), this->duplicatedprocs_.end(), _rank) - this->duplicatedprocs_.begin();
      if(rankIdx == this->duplicatedprocs_.size())
      {
        // TODO: necessary? If `rankIdx` didn't appear in `this->duplicatedprocs_`, we will delete it in the next part
        // new rank in this->duplicatedprocs_, initialize it
        this->duplicatedprocs_.push_back(_rank);
        this->duplicated_points_.emplace_back(std::vector<size_t>());
        this->Nghost_.emplace_back(std::vector<size_t>());
      }
      for(const size_t &pointIdx : sentPoints[i])
      {
        this->duplicated_points_[rankIdx].push_back(pointIdx);
      }
    }
}

/**
 * \author Maor Mizrachi
 * \brief Ensures that the duplicated and ghost arrays contain only the points from/to ranks which are intersecting (sent iff received)
*/
template <typename PointT>
void Voronoi3D<PointT>::EnsureSymmetry(const std::vector<int> &sentProc, const std::vector<std::vector<int>> &recvProcLists)
{
    for(size_t i = 0; i < this->duplicatedprocs_.size(); i++)
    {
        int _rank =  this->duplicatedprocs_[i];
        bool notAppearingInSent = (std::find(sentProc.begin(), sentProc.end(), _rank) == sentProc.end());
        bool notAppearingInAllRecv = std::all_of(recvProcLists.cbegin(), recvProcLists.cend(), [_rank](const std::vector<int> &recvProcList){return std::find(recvProcList.cbegin(), recvProcList.cend(), _rank) == recvProcList.cend();});
        
        if(notAppearingInSent or notAppearingInAllRecv)
        {
            // not in the intersection, remove the rank
            this->duplicatedprocs_.erase(this->duplicatedprocs_.begin() + i);
            this->duplicated_points_.erase(this->duplicated_points_.begin() + i);
            this->Nghost_.erase(this->Nghost_.begin() + i);
            i--;
        }
    }
    ContainerOps::conditional_shrink(this->duplicatedprocs_);
    ContainerOps::conditional_shrink(this->duplicated_points_);
    ContainerOps::conditional_shrink(this->Nghost_);
}

// void Voronoi3D<PointT>::InitialExchange(const std::vector<PointT> &points, std::vector<int> &sentProc, std::vector<std::vector<size_t>> &sentPoints, const MPI_Comm &comm)
// {
//     const EnvironmentAgent *envAgent = this->pointsManager->getEnvironmentAgent();
//     bool supportsFurthestClosestRanks;
//     std::function<HilbertCurveEnvironmentAgent::DistancesVector(const PointT&)> getFurthestClosestRanks;

//     // check if has 'smartAgent' (an agent that can caluclate distances of ranks as well)            
//     const DistributedOctEnvironmentAgent *distribuedOctEnvAgent = dynamic_cast<const DistributedOctEnvironmentAgent*>(envAgent);
//     if(distribuedOctEnvAgent != nullptr)
//     {
//         supportsFurthestClosestRanks = true;
//         getFurthestClosestRanks = [distribuedOctEnvAgent](const PointT &point){return distribuedOctEnvAgent->getClosestFurthestPointsByRanks(point);};
//     }
//     const HilbertTreeEnvironmentAgent *hilbertTreeEnvAgent = dynamic_cast<const HilbertTreeEnvironmentAgent*>(envAgent);
//     if(hilbertTreeEnvAgent != nullptr)
//     {
//         supportsFurthestClosestRanks = true;
//         getFurthestClosestRanks = [hilbertTreeEnvAgent](const PointT &point){return hilbertTreeEnvAgent->getClosestFurthestPointsByRanks(point);};
//     }

//     if(not supportsFurthestClosestRanks)
//     {
//         return;
//     }
    
//     int rank, size;
//     MPI_Comm_rank(comm, &rank);
//     MPI_Comm_size(comm, &size);

//     size_t counter = 0;

//     for(size_t pointIdx = 0; pointIdx < points.size(); pointIdx++)
//     {
//         bool isBorderPoint = false;
//         for(const size_t &tetraIdx : this->PointTetras_[pointIdx])
//         {
//             const Tetrahedron &tet = this->del_.tetras_[tetraIdx];
//             isBorderPoint = (tet.points[0] >= this->Norg_) or (tet.points[1] >= this->Norg_) or (tet.points[2] >= this->Norg_) or (tet.points[3] >= this->Norg_);
//             if(isBorderPoint)
//             {
//                 break;
//             }
//         }
//         if(!isBorderPoint)
//         {
//             continue;
//         }
//         int closestRank = std::numeric_limits<int>::max();
//         double closestDistance = std::numeric_limits<double>::max();
//         auto distances = getFurthestClosestRanks(points[pointIdx]);
//         for(int _rank = 0; _rank < size; _rank++)
//         {
//             if(_rank == rank)
//             {
//                 continue;
//             }
//             if(distances[_rank].first < closestDistance)
//             {
//                 closestDistance = distances[_rank].first;
//                 closestRank = _rank;
//             }
//         }
//         size_t rankIdx = std::distance(sentProc.begin(), std::find(sentProc.begin(), sentProc.end(), closestRank));
//         if(rankIdx == sentProc.size())
//         {
//             sentProc.push_back(closestRank);
//             sentPoints.emplace_back(std::vector<size_t>());
//         }
//         sentPoints[rankIdx].push_back(pointIdx);
//         counter++;
//     }

//     std::vector<size_t> sendLengths(size, 0);
//     std::vector<std::vector<PointT>> toSend;
//     toSend.resize(sentProc.size());
    
//     std::vector<MPI_Request> requests;
//     requests.reserve(4 * sentProc.size()); // heuristic

//     std::vector<size_t> recvLengths(size, 0);

//     for(size_t i = 0; i < sentProc.size(); i++)
//     {
//         int _rank = sentProc[i];
//         sendLengths[_rank] = sentPoints[i].size();
//         toSend[i].reserve(sentPoints[i].size());
//         for(size_t &pointIdx : sentPoints[i])
//         {
//             toSend[i].emplace_back(points[pointIdx]);
//         }
//     }

//     MPI_Alltoall(&sendLengths[0], sizeof(size_t), MPI_BYTE, &recvLengths[0], sizeof(size_t), MPI_BYTE, comm);

//     size_t totalLength = 0; 
//     for(int _rank = 0; _rank < size; _rank++)
//     {
//         if(recvLengths[_rank] > 0)
//         {
//             totalLength += recvLengths[_rank];
//             size_t rankIdx = std::distance(sentProc.begin(), std::find(sentProc.begin(), sentProc.end(), _rank));
//             if(rankIdx != sentProc.size())
//             {
//                 // rank has already been found
//                 continue;
//             }
//             sentProc.push_back(_rank);
//             sentPoints.emplace_back(std::vector<size_t>());
//         }
//     }

//     std::vector<PointData> almostExtraPoints;
//     almostExtraPoints.resize(totalLength);
//     size_t insertedSoFar = 0; 
//     for(const int &_rank : sentProc)
//     {
//         if(recvLengths[_rank] > 0)
//         {
//             // std::cout << "rank " << rank << " is receiving " << recvLengths[_rank] << " from rank " << _rank << ", insertedSoFar is " << insertedSoFar << "(total length: " << totalLength << ")" << std::endl;
//             requests.push_back(MPI_REQUEST_NULL);
//             MPI_Irecv(&almostExtraPoints[insertedSoFar], sizeof(PointData) * recvLengths[_rank], MPI_BYTE, _rank, INITIAL_SENDRECV_TAG, comm, &requests[requests.size() - 1]);
//             size_t dupRankIdx = std::distance(this->duplicatedprocs_.begin(), std::find(this->duplicatedprocs_.begin(), this->duplicatedprocs_.end(), _rank));
//             if(dupRankIdx == this->duplicatedprocs_.size())
//             {
//                 // new rank in this->duplicatedprocs_, initialize it
//                 this->duplicatedprocs_.push_back(_rank);
//                 this->duplicated_points_.emplace_back(std::vector<size_t>());
//                 this->Nghost_.emplace_back(std::vector<size_t>());
//             }
//             for(size_t i = 0; i < recvLengths[_rank]; i++)
//             {
//                 // batchInfo.pointsFromRanks[_rank][i] holds an index of point, but this point will be added to my delaunay, so
//                 // its index there will be this->del_.points_.size() + batchInfo.pointsFromRanks[_rank][i]
//                 this->Nghost_[dupRankIdx].push_back(this->del_.points_.size() + insertedSoFar + i);
//             }
//         }
//     }

//     for(size_t i = 0; i < toSend.size(); i++)
//     {
//         int _rank = sentProc[i];
//         // std::cout << "rank " << rank << " is sending " << toSend[i].size() << " to rank " << _rank << std::endl;
//         requests.push_back(MPI_REQUEST_NULL);
//         MPI_Isend(&toSend[i][0], sizeof(_3DPoint) * toSend[i].size(), MPI_BYTE, _rank, INITIAL_SENDRECV_TAG, comm, &requests[requests.size() - 1]);
//     }

//     if(!requests.empty())
//     {
//         MPI_Waitall(requests.size(), &requests[0], MPI_STATUSES_IGNORE);
//     }   

//     std::vector<PointT> extraPoints;
//     for(const _3DPoint &_point : almostExtraPoints)
//     {
//         extraPoints.emplace_back(PointT(_point.x, _point.y, _point.z));
//     }

//     this->del_.BuildExtra(extraPoints);

//     this->R_.resize(this->del_.tetras_.size());
//     std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
//     this->tetra_centers_.resize(this->R_.size());
//     this->bigtet_ = SetPointTetras();
// }


/**
 * \author Maor Mizrachi
 * \brief Sets the ghost points arrays (duplicatedprocs_, duplicated_points_, Nghost_)
*/
template <typename PointT>
void Voronoi3D<PointT>::SetGhostArray(const std::vector<int> &recvProc, const std::vector<std::vector<size_t>> &recvPoints)
{
    for(size_t i = 0; i < recvProc.size(); i++)
    {
        int _rank = recvProc[i];
        const std::vector<size_t> &receivedFromRank = recvPoints[i];
        size_t rankIdx = std::find(this->duplicatedprocs_.begin(), this->duplicatedprocs_.end(), _rank) - this->duplicatedprocs_.begin();
        if(rankIdx == this->duplicatedprocs_.size())
        {
            // new rank in this->duplicatedprocs_, initialize it
            this->duplicatedprocs_.push_back(_rank);
            this->duplicated_points_.emplace_back(std::vector<size_t>());
            this->Nghost_.emplace_back(std::vector<size_t>());
        }
        for(const size_t &RelativePointIdx : receivedFromRank)
        {
            // batchInfo.pointsFromRanks[_rank][i] holds an index of point, but this point will be added to my delaunay, so
            // its index there will be this->del_.points_.size() + batchInfo.pointsFromRanks[_rank][i]
            this->Nghost_[rankIdx].push_back(this->del_.points_.size() + RelativePointIdx);
        }
    }
}

/**
 * \author Maor Mizrachi
 * \brief Makes load rebalancing if needed, if needed, and initializing the environment agent (the object which is responsible for dividing the space to ranks)
*/
template <typename PointT>
std::vector<PointT> Voronoi3D<PointT>::PrepareToBuildParallel(const std::vector<PointT> &allPoints, const std::vector<double> &allWeights, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing, bool suppressExchange)
{
    if(this->radiuses.size() < allPoints.size())
    {
        this->radiuses.resize(allPoints.size(), RADIUS_UNINITIALIZED);
    }
    if(this->all_CM.size() < allPoints.size())
    {
        this->all_CM.resize(allPoints.size());
    }
    
    std::chrono::high_resolution_clock::time_point start, end;
    
    assert(this->pointsManager != nullptr);

    rank_t rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    
    int canDoRebalance = ((not suppressRebalancing) and (indicesToBuild.size() == allPoints.size()))? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &canDoRebalance, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    bool allowRebalance = (canDoRebalance == 1);

    int canDoExchange = (not suppressExchange) ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &canDoExchange, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    bool allowExchange = (canDoExchange == 1);

    if(suppressExchange)
        this->allPointsWeights.resize(allPoints.size(), 1.0);

    std::vector<VoronoiPayload<PointT>> payloads(allPoints.size());
    for(size_t i = 0; i < allPoints.size(); i++)
        payloads[i] = VoronoiPayload<PointT>(this->radiuses[i], this->all_CM[i]);

    // allPoints are this rank's own points; non-participating points must travel
    // too, since they act as neighbours of the participating ones.
    PointsExchangeResult<PointT, VoronoiPayload<PointT>> exchangeResult = this->pointsManager->update(allPoints, allowExchange? allWeights : this->allPointsWeights, payloads, indicesToBuild, allowRebalance, allowExchange, ExchangeScope::AllPointsFlagIndices);

    this->allMyPoints = std::move(exchangeResult.newPoints);
    this->radiuses.resize(exchangeResult.newPayloads.size());
    this->all_CM.resize(exchangeResult.newPayloads.size());
    for(size_t i = 0; i < exchangeResult.newPayloads.size(); i++)
    {
        this->radiuses[i] = exchangeResult.newPayloads[i].radius;
        this->all_CM[i] = exchangeResult.newPayloads[i].CM;
    }
    this->sentprocs_ = std::move(exchangeResult.sentProcessors);
    this->sentpoints_ = std::move(exchangeResult.sentIndicesToProcessors);
    this->self_index_ = std::move(exchangeResult.indicesToSelf);
    this->allPointsWeights = std::move(exchangeResult.newWeights);

    assert(this->allMyPoints.size() == this->allPointsWeights.size());

    std::vector<PointT> new_points;
    this->indicesInAllMyPoints = AllPointsMap();
    size_t numOfSelfPoints = this->self_index_.size();

    // this loop determines the points list, and the matching indices of each point (in the points list) to the long points list
    size_t allPointsSize = this->allMyPoints.size();
    // (the keys come in increasing order: appended, not searched for)
    this->indicesInAllMyPoints.reserve(allPointsSize);
    new_points.reserve(allPointsSize);
    for(size_t pointIdx = 0; pointIdx < allPointsSize; pointIdx++)
    {
        if(exchangeResult.participatingIndices.at(pointIdx))
        {
            this->indicesInAllMyPoints.emplace_hint(this->indicesInAllMyPoints.end(), new_points.size(), pointIdx);
            new_points.push_back(this->allMyPoints[pointIdx]);
        }
    }
    
    this->BuildInitialize(new_points.size());

    return new_points;
}

/**
 * Shuffling or adding more points. The input for this function is a list of points, and a masks list. The mask list is a list of indices, that says
 * for each point in the points list, what's its matching points in the old points list (the current tesselation). If the point is new, the mask should be higher
 * then the current number of points in the tesselation.
*/
template <typename PointT>
void Voronoi3D<PointT>::PreparePoints(const std::vector<PointT> &points, const std::vector<size_t> &mask)
{
    if(points.size() != mask.size())
    {
        MadVoro::Exception::MadVoroException eo("In Voronoi3D<PointT>::PreparePoints, mask size is not equal to the points size");
        eo.addEntry("Mask size", mask.size());
        eo.addEntry("Points size", points.size());
        throw eo;
    }
    size_t originalPointsNum = this->allMyPoints.size();
    size_t newPointsNum = points.size();

    std::vector<IVec> oldPoints;
    for(size_t i = 0; i < newPointsNum; i++)
    {
        size_t matchingPointIdx = mask[i];
        if(matchingPointIdx < originalPointsNum)
        {
            // this point has a matching old point
            oldPoints.emplace_back(points[i], matchingPointIdx);
        }
    }

    std::vector<double> newRadiuses(newPointsNum, RADIUS_UNINITIALIZED);
    if(!oldPoints.empty())
    {
        OctTree<IVec> oldPointsTree(this->ll_, this->ur_, oldPoints);
        newRadiuses = std::vector<double>(newPointsNum);
        for(size_t i = 0; i < newPointsNum; i++)
        {
            size_t matchingPointIdx = mask[i];
            double radius;

            if(matchingPointIdx >= originalPointsNum)
            {
                // the point is a new, but we take its initial radius to be the same as the closest point's radius
                if(newPointsNum > 1)
                {
                    size_t closestPointIdx = oldPointsTree.closestPoint(points[i]).getIndex();
                    radius = this->radiuses.at(closestPointIdx);
                }
                else
                    radius = abs(this->ll_ - this->ur_);
            }
            else
            {
                // old point, copy the radius
                radius = this->radiuses[matchingPointIdx];
            }
            newRadiuses[i] = radius;
        }
    }
    // copy the radiuses into the radiuses array
    this->radiuses = std::move(newRadiuses);
}

template <typename PointT>
void Voronoi3D<PointT>::UpdatePointsTree(const std::vector<PointT> &activePoints)
{    
    auto start = std::chrono::high_resolution_clock::now();

    std::vector<size_t> indices(this->allMyPoints.size());
    std::iota(indices.begin(), indices.end(), 0);
    this->allMyPointsTree = this->BuildPointsTree(indices, [this](size_t i) -> const PointT & { return this->allMyPoints[i]; });

    if(this->allMyPoints.size() == activePoints.size())
    {
        // not a real parital build
        this->myPointsTree = this->allMyPointsTree;
    }
    else
    {
        indices.resize(this->Norg_);
        this->myPointsTree = this->BuildPointsTree(indices, [this](size_t i) -> const PointT & { return this->allMyPoints[this->indicesInAllMyPoints[i]]; });
    }
    auto end = std::chrono::high_resolution_clock::now();

    rank_t rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if(rank == 0)
    {
        std::cout << "Time for tree: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }
}
 
template <typename PointT>
bool Voronoi3D<PointT>::DidRebalance(void) const
{
    return this->pointsManager->didRebalance();
}

template <typename PointT>
std::vector<PointT> Voronoi3D<PointT>::BuildPartiallyParallel(const std::vector<PointT> &allPoints, const std::vector<double> &allWeights, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing, bool suppressExchange)
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    for(const size_t &idx : indicesToBuild)
    {
        if(idx >= allPoints.size())
        {
            MadVoro::Exception::MadVoroException eo("BuildParatiallyParallel: Illegal point was given");
            eo.addEntry("Index", idx);
            eo.addEntry("Size", allPoints.size());
            throw eo;
        }
    }

    std::chrono::high_resolution_clock::time_point start, end;
    START_TIMER_PREEMPTIVE("Prepare to build");

    start = std::chrono::high_resolution_clock::now();

    std::vector<PointT> activePoints = this->PrepareToBuildParallel(allPoints, allWeights, indicesToBuild, suppressRebalancing, suppressExchange);
    end = std::chrono::high_resolution_clock::now();
    if(rank == 0)
    {
        std::cout << "Time for preparing (hilbert tree + load balancing): " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    // every rank builds the same way (the subdomains exchange ghosts collectively)
    int useSubdomains = this->UsesThreadSubdomains() ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &useSubdomains, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    if(useSubdomains == 1)
    {
        const auto subdomainStart = std::chrono::high_resolution_clock::now(); // TEMPORARY profiling
        this->BuildFromThreadSubdomains(size > 1);
        const auto subdomainEnd = std::chrono::high_resolution_clock::now();
        this->ExchangeGhostVolumes();
        if(rank == 0)
        {
            std::cout << "PROFILE BuildFromThreadSubdomains " << std::chrono::duration<double>(subdomainEnd - subdomainStart).count()
                      << " s, ExchangeGhostVolumes " << std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - subdomainEnd).count()
                      << " s" << std::endl;
        }
        return activePoints;
    }
    {
        int myPts = static_cast<int>(activePoints.size());
        int maxPts = myPts, minPts = myPts;
        MPI_Allreduce(MPI_IN_PLACE, &maxPts, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &minPts, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (rank == 0)
            std::cout << "Post-LB point distribution: max=" << maxPts << ", min=" << minPts << std::endl;
    }

    start = std::chrono::high_resolution_clock::now();

    std::vector<size_t> order;

    // Initialize the Delaunay structure on every rank.  Empty ranks still need
    // the four bounding-tetrahedron points before the collective ghost build;
    // otherwise BuildExtra() sees an uninitialized point array.
    std::pair<PointT, PointT> bounding_box =
        std::make_pair(this->ll_, this->ur_);
    for(const PointT &point : activePoints)
    {
        bounding_box.first.x = std::min(bounding_box.first.x, point.x);
        bounding_box.second.x = std::max(bounding_box.second.x, point.x);
        bounding_box.first.y = std::min(bounding_box.first.y, point.y);
        bounding_box.second.y = std::max(bounding_box.second.y, point.y);
        bounding_box.first.z = std::min(bounding_box.first.z, point.z);
        bounding_box.second.z = std::max(bounding_box.second.z, point.z);
    }

    order = HilbertOrder3D(activePoints, voronoi_detail::PointsParallelFor, static_cast<unsigned>(VOLT::Threads("madvoro.build.points")));
    this->del_.Build(activePoints, bounding_box.second, bounding_box.first, order);

    // updates the radiuses array of the tetrahedra, as well as the lists for each point what tetras it belongs to
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();

    // MPI_Barrier(MPI_COMM_WORLD);

    end = std::chrono::high_resolution_clock::now();
    if(rank == 0)
    {
        std::cout << "Time for initial build: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    if(this->radiuses.size() < this->Norg_)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D:BuildPartiallyParallel: wrong size of radiuses array");
        eo.addEntry("Rank", rank);
        eo.addEntry("radiuses.size()", this->radiuses.size());
        eo.addEntry("Norg_", this->Norg_);
        throw eo;
    }

    START_TIMER_PREEMPTIVE("Tree construction");

    this->UpdatePointsTree(activePoints);
    
    START_TIMER_PREEMPTIVE("Radiuses calculation");
    start = std::chrono::high_resolution_clock::now();
    this->UpdateRadiuses(activePoints);    
    end = std::chrono::high_resolution_clock::now();

    if(rank == 0)
    {
        std::cout << "Time for radiuses: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    START_TIMER_PREEMPTIVE("Range agent update");

    start = std::chrono::high_resolution_clock::now();
    this->UpdateRangeFinder();
    end = std::chrono::high_resolution_clock::now();

    if(rank == 0)
    {
        std::cout << "Time for range agent: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    START_TIMER_PREEMPTIVE("Bringing ghosts");

    this->BringGhostPointsToBuild(MPI_COMM_WORLD);

    START_TIMER_PREEMPTIVE("Building voronoi");

    start = std::chrono::high_resolution_clock::now();
    
    CM_.resize(del_.points_.size());
    ContainerOps::conditional_shrink(CM_);
    volume_.resize(Norg_);
    ContainerOps::conditional_shrink(volume_);

    if(not activePoints.empty())
    {
        // Create Voronoi
        BuildVoronoi(order);
    }


    // todo: why?
    // std::vector<double>().swap(this->R_);
    // std::vector<tetra_vec>().swap(this->PointTetras_);

    this->UpdateCMs();

    this->ExchangeGhostVolumes();

    end = std::chrono::high_resolution_clock::now();

    if(rank == 0)
    {
        std::cout << "Time for build Voronoi from Delaunay: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    // save the list of the real ghost points
    // this->FilterRealGhostPoints();
    return activePoints;
}

/**
 * \brief Gives the ghost points the volumes of their cells in the ranks that own them.
*/
template <typename PointT>
void Voronoi3D<PointT>::ExchangeGhostVolumes(void)
{
    const std::vector<rank_t> &correspondents = this->GetDuplicatedProcs();
    const std::vector<std::vector<size_t>> &indices = this->GetDuplicatedPoints();
    // The records list the points sent by their indices among all the rank's points, which
    // in a partial build are not the cells' indices (and a point not built has no volume)
    std::vector<double> allVolumes(this->GetAllPointsNo(), 0.0);
    for(size_t k = 0; k < this->Norg_; ++k)
    {
        allVolumes[this->indicesInAllMyPoints.at(k)] = this->volume_[k];
    }
    std::vector<std::vector<double>> exchange = MPI_exchange_data_indexed(correspondents, allVolumes, indices);
    const std::vector<std::vector<size_t>> &ghost_indices = this->GetGhostIndeces();
    this->volume_.resize(this->GetTotalPointNumber(), 0.0);
    for(size_t i = 0; i < correspondents.size(); ++i)
    {
        const std::vector<double> &data = exchange[i];
        for(size_t j = 0; j < data.size(); ++j)
            this->volume_.at(ghost_indices.at(i).at(j)) = data[j];
    }
}

inline boost::container::flat_map<size_t, std::pair<rank_t, size_t>> GetGhostInfo(const std::vector<rank_t> &duplicatedProcs, const std::vector<std::vector<size_t>> &duplicatedPoints, const std::vector<std::vector<size_t>> &Nghost, const boost::container::flat_map<size_t, std::pair<rank_t, size_t>> &whereNow)
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    std::vector<std::vector<std::pair<rank_t, size_t>>> toSend(size);

    for(size_t i = 0; i < duplicatedProcs.size(); i++)
    {
        rank_t _rank = duplicatedProcs[i];
        const std::vector<size_t> &dupPoints = duplicatedPoints[i]; // points I sent to `_rank`
        for(size_t j = 0; j < dupPoints.size(); j++)
        {
            size_t pointIdx = dupPoints[j];
            auto it = whereNow.find(pointIdx);
            assert(it != whereNow.end());
            toSend[_rank].push_back(it->second);
        }
    }

    std::vector<std::vector<std::pair<rank_t, size_t>>> received = MPI_Exchange_all_to_all_sparse(toSend, MPI_COMM_WORLD);
    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> ghostsInfo;
    for(size_t i = 0; i < duplicatedProcs.size(); i++)
    {
        rank_t _rank = duplicatedProcs[i];
        const std::vector<size_t> &NghostOfRank = Nghost[i];
        const std::vector<std::pair<rank_t, size_t>> &receivedFromRank = received[_rank];
        assert(NghostOfRank.size() == receivedFromRank.size());
        for(size_t j = 0; j < NghostOfRank.size(); j++)
        {
            size_t oldIndex = NghostOfRank[j];
            ghostsInfo.emplace(oldIndex, receivedFromRank[j]);
        }
    }
    return ghostsInfo;
}

inline boost::container::flat_map<size_t, std::pair<rank_t, size_t>> GetRemoteIndices(const std::vector<size_t> &selfIndex, const std::vector<rank_t> &sentProcs, const std::vector<std::vector<size_t>> &sentPoints)
{    
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    std::vector<size_t> sentPointsNum(size, 0), recvPointsNum(size);
    for(size_t i = 0; i < sentProcs.size(); i++)
    {
        rank_t _rank = sentProcs[i];
        sentPointsNum[_rank] = sentPoints[i].size();
    }
    MPI_Alltoall(sentPointsNum.data(), 1, MPI_UNSIGNED_LONG_LONG, recvPointsNum.data(), 1, MPI_UNSIGNED_LONG_LONG, MPI_COMM_WORLD);

    // Offsets must follow processesSend order (matching dataExchange output ordering)
    std::vector<size_t> newPointsOffsets(size, 0);
    size_t currentOffset = selfIndex.size();
    for(size_t i = 0; i < sentProcs.size(); i++)
    {
        rank_t _rank = sentProcs[i];
        newPointsOffsets[_rank] = currentOffset;
        currentOffset += recvPointsNum[_rank];
    }

    std::vector<size_t> remoteOffsets(size);
    MPI_Alltoall(newPointsOffsets.data(), 1, MPI_UNSIGNED_LONG_LONG, remoteOffsets.data(), 1, MPI_UNSIGNED_LONG_LONG, MPI_COMM_WORLD);

    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> whereNow;

    // first my points
    for(size_t i = 0; i < selfIndex.size(); i++)
    {
        size_t previousIdx = selfIndex[i];
        size_t newIdx = i;
        whereNow[previousIdx] = std::make_pair(rank, newIdx);
    }

    // now other
    for(size_t i = 0; i < sentProcs.size(); i++)
    {
        rank_t _rank = sentProcs[i];
        const std::vector<size_t> &sentPointsOfRank = sentPoints[i];
        for(size_t j = 0; j < sentPointsOfRank.size(); j++)
        {
            size_t previousIdx = sentPointsOfRank[j];
            size_t newIdx = remoteOffsets[_rank] + j;
            whereNow[previousIdx] = std::make_pair(_rank, newIdx);
        }
    }
    return whereNow;
}

struct MockMeshGhostAsk
{
    rank_t receiver = 0;
    size_t pointIndex = 0;
    double imageTx = 0.0;
    double imageTy = 0.0;
    double imageTz = 0.0;

    bool operator==(MockMeshGhostAsk const &other) const
    {
        return receiver == other.receiver
            && pointIndex == other.pointIndex
            && imageTx == other.imageTx
            && imageTy == other.imageTy
            && imageTz == other.imageTz;
    }

    bool operator<(MockMeshGhostAsk const &other) const
    {
        if(receiver != other.receiver)
        {
            return receiver < other.receiver;
        }
        if(pointIndex != other.pointIndex)
        {
            return pointIndex < other.pointIndex;
        }
        if(imageTx != other.imageTx)
        {
            return imageTx < other.imageTx;
        }
        if(imageTy != other.imageTy)
        {
            return imageTy < other.imageTy;
        }
        return imageTz < other.imageTz;
    }
};

template <typename PointT>
void Voronoi3D<PointT>::MockMesh(void)
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    const bool periodic = this->HasPeriodicBoundaries();
    // Every rank rebuilds the same way (the serial rebuild's exchanges are collective)
    int useSubdomains = (this->threadSubdomainCount_ > 0 and not periodic) ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &useSubdomains, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    if(periodic)
    {
        this->ReportUnusedThreadSubdomains();
    }
    // MADVORO_LB_TIMING=1 prints each phase's max and average over the ranks (collective)
    static const bool lbTiming = std::getenv("MADVORO_LB_TIMING") != nullptr;
    auto _prof = [&](const char *label, double localTime)
    {
        if(not lbTiming)
        {
            return;
        }
        struct { double val; int rank; } localIn{localTime, rank}, globalMax;
        MPI_Allreduce(&localIn, &globalMax, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD);
        double globalSum = 0;
        MPI_Allreduce(&localTime, &globalSum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        if(rank == 0)
            std::cout << label << ": max=" << globalMax.val << "s (rank " << globalMax.rank
                      << "), avg=" << globalSum / size << "s" << std::endl;
    };
    auto _t0 = std::chrono::high_resolution_clock::now();
    auto _t1 = _t0;
    auto _mark = _t0;
    auto _phase = [&](const char *label)
    {
        _prof(label, std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - _mark).count());
        _mark = std::chrono::high_resolution_clock::now();
    };
    
    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> whereNow = GetRemoteIndices(this->self_index_, this->sentprocs_, this->sentpoints_); // previous point -> holder (rank + index)
    assert(whereNow.size() == this->Norg_);
    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> ghostsInfo = GetGhostInfo(this->duplicatedprocs_, this->duplicated_points_, this->Nghost_, whereNow); // previous ghost -> holder (rank + index)
    _phase("MockMesh: RemoteIndices+GhostInfo");

    std::vector<PointT> delaunayPoints = this->del_.points_;

    std::vector<PointT> new_points;
    this->indicesInAllMyPoints = AllPointsMap();

    // this loop determines the points list, and the matching indices of each point (in the points list) to the long points list
    size_t allPointsSize = this->allMyPoints.size();
    for(size_t pointIdx = 0; pointIdx < allPointsSize; pointIdx++)
    {
        this->indicesInAllMyPoints[new_points.size()] = pointIdx;
        new_points.push_back(this->allMyPoints[pointIdx]);
    }
    
    // now find what ghosts should be sent
    std::vector<std::vector<MockMeshGhostAsk>> askToSend(size); // [sender][(receiver, point, imageTranslation)...]
    std::vector<std::vector<PointT>> mirrorsToSend(size);
    std::vector<std::vector<PointT>> periodicExtrasToBuild(size);

    auto periodicTranslationAt = [&](size_t delaunayIndex) -> PointT
    {
        if(!periodic || delaunayIndex >= this->periodicImageTranslation_.size())
        {
            return PointT();
        }
        return this->periodicImageTranslation_[delaunayIndex];
    };

    auto addAskToSend = [&](rank_t sender, rank_t receiver, size_t pointIndex, PointT const &imageTranslation)
    {
        if(sender == receiver)
        {
            return;
        }
        askToSend[sender].push_back(MockMeshGhostAsk{receiver, pointIndex, imageTranslation.x, imageTranslation.y, imageTranslation.z});
    };

    auto addPeriodicGhostOrAsk = [&](rank_t sender, rank_t receiver, size_t pointIndex, size_t oldNeighborIndex)
    {
        PointT imageTranslation = periodicTranslationAt(oldNeighborIndex);
        if(periodic)
        {
            if(imageTranslation.x != typename PointT::coord_type(0)
                || imageTranslation.y != typename PointT::coord_type(0)
                || imageTranslation.z != typename PointT::coord_type(0))
            {
                if(sender == receiver)
                {
                    periodicExtrasToBuild[receiver].push_back(delaunayPoints[oldNeighborIndex]);
                    return;
                }
            }
            else if(sender == receiver)
            {
                return;
            }
        }
        addAskToSend(sender, receiver, pointIndex, imageTranslation);
    };

    size_t previousN = this->Norg_;

    // Resolves the pre-image of a periodic image in the previous mesh. This runs before
    // BuildInitialize, so the points tree and the resolution cache still describe that mesh. The
    // match is verified against the untranslated position, because an unverified nearest point is
    // an arbitrary cell whenever the pre-image is not local.
    auto resolveOldPreImage = [&](size_t oldImageIndex) -> size_t
    {
        const size_t preImage = this->ResolvePeriodicImageIndex(oldImageIndex);
        if(preImage >= previousN)
        {
            return previousN;
        }
        PointT expected = delaunayPoints[oldImageIndex] - periodicTranslationAt(oldImageIndex);
        this->WrapPeriodicPoint(expected);
        if(fastabs(delaunayPoints[preImage] - expected) > 1e-8 * fastabs(this->ur_ - this->ll_))
        {
            return previousN;
        }
        return preImage;
    };

    std::vector<size_t> neighbor_buf;
    for(size_t i = 0; i < previousN; i++)
    {
        // looking for previous point `i`
        const auto &[newOwner, newIndex] = whereNow.at(i);
        this->GetNeighbors(i, neighbor_buf);
        for(size_t neighbor : neighbor_buf)
        {
            // looking for previous neighbor `neighbor`
            if(neighbor < previousN)
            {
                // original point and neighbor are both local
                const auto &[neighborNewOwner, neighborNewIndex] = whereNow.at(neighbor);
                addAskToSend(neighborNewOwner, newOwner, neighborNewIndex, periodicTranslationAt(neighbor));
            }
            else
            {
                assert(neighbor >= previousN + 4); // 4 for the big tetra
                // neighbor is either a ghost, a periodic image, or a mirror
                auto it = ghostsInfo.find(neighbor);
                if(it != ghostsInfo.end())
                {
                    // neighbor is a ghost
                    const auto &[neighborNewOwner, neighborNewIndex] = it->second;
                    addPeriodicGhostOrAsk(neighborNewOwner, newOwner, neighborNewIndex, neighbor);
                }
                else if(this->IsPeriodicImage(neighbor))
                {
                    // A periodic image has to follow its pre-image, not the cell it borders.
                    // Repartitioning can hand the two to different ranks, and rebuilding the image on
                    // the cell's rank alone leaves it with no owner to exchange its state and centroid
                    // with. Route it the same way as any other ghost of the pre-image.
                    const size_t preImage = resolveOldPreImage(neighbor);
                    if(preImage < previousN)
                    {
                        const auto &[preImageNewOwner, preImageNewIndex] = whereNow.at(preImage);
                        addPeriodicGhostOrAsk(preImageNewOwner, newOwner, preImageNewIndex, neighbor);
                    }
                    else
                    {
                        periodicExtrasToBuild[newOwner].push_back(delaunayPoints[neighbor]);
                    }
                }
                else
                {
                    // Mirror across a non-periodic box face.
                    mirrorsToSend[newOwner].push_back(delaunayPoints[neighbor]);
                }
            }
        }
    }

    // mirrorsToSend = std::vector<std::vector<PointT>>(size, allMirrors); // todo: remove
    
    _phase("MockMesh: CollectGhostAsks");
    _t0 = std::chrono::high_resolution_clock::now();
    for(std::vector<MockMeshGhostAsk> &asksForSender : askToSend)
    {
        if(asksForSender.size() > 1)
        {
            std::sort(asksForSender.begin(), asksForSender.end());
            asksForSender.erase(std::unique(asksForSender.begin(), asksForSender.end()), asksForSender.end());
        }
    }
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildAskToSend", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<rank_t, std::vector<MockMeshGhostAsk>>> whatIshouldSend =
        MPI_Exchange_sparse_by_rank(askToSend, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 2);
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("AskToSendExchange", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
    std::vector<std::vector<PointT>> whatIShouldSendToRanks(size);

    std::vector<rank_t> newDuplicatedProcs;
    std::vector<std::vector<size_t>> newDuplicatedPoints;
    boost::container::flat_map<rank_t, boost::container::flat_set<MockMeshGhostAsk>> sentToProcessors;
    boost::container::flat_map<rank_t, size_t> procsToIndices;

    for(const auto &[_requestingRank, sendInfo] : whatIshouldSend)
    {
        for(const MockMeshGhostAsk &ask : sendInfo)
        {
            if(ask.receiver == rank)
            {
                continue;
            }
            auto it = procsToIndices.find(ask.receiver);
            size_t idx = newDuplicatedProcs.size();
            if(it == procsToIndices.end())
            {
                newDuplicatedProcs.push_back(ask.receiver);
                newDuplicatedPoints.emplace_back();
                procsToIndices[ask.receiver] = idx;
            }
            else
            {
                idx = it->second;
            }
            std::vector<size_t> &newDuplicatedPointsOfRank = newDuplicatedPoints[idx];

            boost::container::flat_set<MockMeshGhostAsk> &sentToRank = sentToProcessors[ask.receiver];
            if(sentToRank.insert(ask).second)
            {
                whatIShouldSendToRanks[ask.receiver].push_back(new_points[ask.pointIndex] + PointT(ask.imageTx, ask.imageTy, ask.imageTz));
                newDuplicatedPointsOfRank.push_back(ask.pointIndex);
            }
        }
    }
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildSendToRanks", std::chrono::duration<double>(_t1 - _t0).count());

    _t0 = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<rank_t, std::vector<PointT>>> receivedByRanks =
        MPI_Exchange_sparse_by_rank(whatIShouldSendToRanks, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 3);
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("FinalPointsExchange", std::chrono::duration<double>(_t1 - _t0).count());

    // The ghosts other ranks sent, in the order they arrived: their positions, and in `Nghost`
    // (by rank, as newDuplicatedProcs) their indices in the mesh, from `firstIndex` on
    const auto receivedGhosts = [&](size_t firstIndex, std::vector<PointT> &ghosts, std::vector<std::vector<size_t>> &Nghost)
    {
        size_t currentIndex = firstIndex;
        for(const auto &[_rank, receivedFromRank] : receivedByRanks)
        {
            if(receivedFromRank.empty())
            {
                continue;
            }
            assert(_rank != rank); // not me
            size_t idx = std::distance(newDuplicatedProcs.begin(), std::find(newDuplicatedProcs.begin(), newDuplicatedProcs.end(), _rank));
            if(idx == newDuplicatedProcs.size())
            {
                MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::MockMesh: received from an unexpected rank");
                eo.addEntry("My rank", rank);
                eo.addEntry("Received from rank", _rank);
                throw eo;
            }
            assert(idx != newDuplicatedProcs.size());
            std::vector<size_t> &NghostOfRank = Nghost[idx];

            for(const PointT &point : receivedFromRank)
            {
                ghosts.push_back(point);
                NghostOfRank.push_back(currentIndex);
                currentIndex++;
            }
        }
    };

    if(useSubdomains == 1)
    {
        // A build from thread subdomains in which the rank already has every ghost it needs:
        // the subdomains search only each other and these ghosts (no other rank), which
        // follow the rank's points and the four bounding points. The ghosts are recorded
        // first: the build gives them the centroids of their cells through the records.
        this->BuildInitialize(new_points.size());
        std::vector<PointT> ghosts;
        std::vector<std::vector<size_t>> newNghost(newDuplicatedProcs.size());
        receivedGhosts(this->Norg_ + 4, ghosts, newNghost);
        this->duplicatedprocs_ = std::move(newDuplicatedProcs);
        this->duplicated_points_ = std::move(newDuplicatedPoints);
        this->Nghost_ = std::move(newNghost);
        this->BuildFromThreadSubdomains(false, &ghosts);
        this->ExchangeGhostVolumes();
        _phase("MockMesh: thread subdomains");
        return;
    }

    _mark = std::chrono::high_resolution_clock::now();
    this->BuildInitialize(new_points.size());
    std::vector<size_t> order;
    // A rebalanced rank may own no cells.  It must still initialize the
    // bounding tetrahedron before participating in ghost reconstruction.
    std::pair<PointT, PointT> bounding_box =
        std::make_pair(this->ll_, this->ur_);
    for(const PointT &point : new_points)
    {
        bounding_box.first.x = std::min(bounding_box.first.x, point.x);
        bounding_box.second.x = std::max(bounding_box.second.x, point.x);
        bounding_box.first.y = std::min(bounding_box.first.y, point.y);
        bounding_box.second.y = std::max(bounding_box.second.y, point.y);
        bounding_box.first.z = std::min(bounding_box.first.z, point.z);
        bounding_box.second.z = std::max(bounding_box.second.z, point.z);
    }
    order = HilbertOrder3D(new_points);
    this->del_.Build(new_points, bounding_box.second, bounding_box.first, order);
    _phase("MockMesh: HilbertOrder+DelaunayBuild");
    if(periodic)
    {
        this->periodicImageTranslation_.assign(this->del_.points_.size(), PointT());
    }
    // updates the radiuses array of the tetrahedra, as well as the lists for each point what tetras it belongs to
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();
    _phase("MockMesh: SetPointTetras");

    this->UpdatePointsTree(new_points);
    _phase("MockMesh: UpdatePointsTree");

    _t0 = std::chrono::high_resolution_clock::now();
    this->UpdateRadiuses(new_points);
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("UpdateRadiuses", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
    this->UpdateRangeFinder();
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("UpdateRangeFinder", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
    if(periodic)
    {
        auto periodicExtrasResult = MPI_Exchange_sparse_by_rank(periodicExtrasToBuild, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 1);
        _t1 = std::chrono::high_resolution_clock::now();
        _prof("PeriodicExtrasExchange", std::chrono::duration<double>(_t1 - _t0).count());
        _t0 = std::chrono::high_resolution_clock::now();
        for(const auto &[_senderRank, incomingExtras] : periodicExtrasResult)
        {
            if(this->Norg_ > 0 && !incomingExtras.empty())
            {
                this->BuildExtraTracked(incomingExtras);
            }
        }
        _t1 = std::chrono::high_resolution_clock::now();
        _prof("BuildExtraTracked(periodic images)", std::chrono::duration<double>(_t1 - _t0).count());
        _t0 = std::chrono::high_resolution_clock::now();
    }
    auto _mirrorsResult = MPI_Exchange_sparse_by_rank(mirrorsToSend, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 1);
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("MirrorsExchange", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
    // A mirror comes once for each old cell it bordered that moved here (possibly from several
    // ranks): add each once (the Delaunay cannot take a point twice)
    std::set<std::array<typename PointT::coord_type, 3>> addedMirrors;
    for(const auto &[_senderRank, incomingMirrors] : _mirrorsResult)
    {
        std::vector<PointT> newMirrors;
        for(const PointT &mirror : incomingMirrors)
        {
            if(addedMirrors.insert({mirror.x, mirror.y, mirror.z}).second)
            {
                newMirrors.push_back(mirror);
            }
        }
        if(this->Norg_ > 0 && !newMirrors.empty())
        {
            this->del_.BuildExtra(newMirrors);
        }
    }
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildExtra(mirrors)", std::chrono::duration<double>(_t1 - _t0).count());
    _mark = std::chrono::high_resolution_clock::now();

    std::vector<PointT> buildExtra;
    std::vector<std::vector<size_t>> newNghost(newDuplicatedProcs.size());
    receivedGhosts(this->del_.points_.size(), buildExtra, newNghost);

    if(periodic && !buildExtra.empty())
    {
        this->BuildExtraTracked(buildExtra);
    }
    else if(!buildExtra.empty())
    {
        this->del_.BuildExtra(buildExtra);
    }
    _phase("MockMesh: BuildExtra(final ghosts)");
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = this->SetPointTetras();
    _phase("MockMesh: SetPointTetras(final)");

    this->duplicatedprocs_ = std::move(newDuplicatedProcs);
    this->duplicated_points_ = std::move(newDuplicatedPoints);
    this->Nghost_ = std::move(newNghost);

    CM_.resize(del_.points_.size());
    ContainerOps::conditional_shrink(CM_);
    volume_.resize(Norg_);
    ContainerOps::conditional_shrink(volume_);

    if(not new_points.empty())
    {
        // Create Voronoi
        this->BuildVoronoi(order);
    }
    _phase("MockMesh: BuildVoronoi");

    this->UpdateCMs();
    _phase("MockMesh: UpdateCMs");
#ifdef MADVORO_WITH_MPI
    {
        const std::vector<rank_t> &correspondents = this->GetDuplicatedProcs();
        const std::vector<std::vector<size_t>> &indices = this->GetDuplicatedPoints();
        std::vector<std::vector<double>> exchange = MPI_exchange_data_indexed(correspondents, this->volume_, indices);
        const std::vector<std::vector<size_t>> &ghost_indices = this->GetGhostIndeces();
        this->volume_.resize(this->GetTotalPointNumber(), 0.0);
        for(size_t i = 0; i < correspondents.size(); ++i)
        {
            const std::vector<double> &data = exchange[i];
            for(size_t j = 0; j < data.size(); ++j)
                this->volume_.at(ghost_indices.at(i).at(j)) = data[j];
        }
    }
#endif // MADVORO_WITH_MPI
    _phase("MockMesh: VolumeExchange");
}

template <typename PointT>
void Voronoi3D<PointT>::SetLoadBalancer(std::shared_ptr<LoadBalancer<PointT>> loadBalancer)
{
    assert(this->pointsManager != nullptr);
    this->pointsManager->setLoadBalancer(loadBalancer);

    std::vector<PointT> previousPoints = this->allMyPoints;
    std::vector<size_t> allIndices(previousPoints.size());
    std::iota(allIndices.begin(), allIndices.end(), 0);

    std::vector<VoronoiPayload<PointT>> payloads(previousPoints.size());
    for(size_t i = 0; i < previousPoints.size(); i++)
        payloads[i] = VoronoiPayload<PointT>(this->radiuses[i], this->all_CM[i]);

    const auto _lbStart = std::chrono::high_resolution_clock::now();
    PointsExchangeResult<PointT, VoronoiPayload<PointT>> exchangeResult = this->pointsManager->update(previousPoints, this->allPointsWeights, payloads, allIndices, false);
    if(std::getenv("MADVORO_LB_TIMING") != nullptr)
    {
        int _rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &_rank);
        double _local = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - _lbStart).count(), _max = 0;
        MPI_Allreduce(&_local, &_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        if(_rank == 0)
            std::cout << "SetLoadBalancer: points exchange max=" << _max << "s (" << previousPoints.size() << " points on rank 0 before)" << std::endl;
    }

    this->allMyPoints = std::move(exchangeResult.newPoints);
    this->radiuses.resize(exchangeResult.newPayloads.size());
    this->all_CM.resize(exchangeResult.newPayloads.size());
    for(size_t i = 0; i < exchangeResult.newPayloads.size(); i++)
    {
        this->radiuses[i] = exchangeResult.newPayloads[i].radius;
        this->all_CM[i] = exchangeResult.newPayloads[i].CM;
    }
    this->sentprocs_ = std::move(exchangeResult.sentProcessors);
    this->sentpoints_ = std::move(exchangeResult.sentIndicesToProcessors);
    this->self_index_ = std::move(exchangeResult.indicesToSelf);
    this->allPointsWeights = std::move(exchangeResult.newWeights);

    this->MockMesh();
}

template <typename PointT>
void Voronoi3D<PointT>::PresetLoadBalancer(std::shared_ptr<LoadBalancer<PointT>> loadBalancer)
{
    assert(this->pointsManager != nullptr);
    this->pointsManager->setLoadBalancer(loadBalancer);
}

template <typename PointT>
void Voronoi3D<PointT>::Rebalance(const std::vector<double> &weights)
{
    if(this->pointsManager == nullptr)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::Rebalance: pointsManager is nullptr");
        throw eo;
    }

    if(weights.size() != this->allMyPoints.size())
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::Rebalance: weights.size() != allMyPoints.size()");
        eo.addEntry("weights.size()", weights.size());
        eo.addEntry("allMyPoints.size()", this->allMyPoints.size());
        throw eo;
    }
    
    std::vector<PointT> previousPoints = this->allMyPoints;
    std::vector<size_t> allIndices(previousPoints.size());
    std::iota(allIndices.begin(), allIndices.end(), 0);
    std::vector<VoronoiPayload<PointT>> payloads(previousPoints.size());
    for(size_t i = 0; i < previousPoints.size(); i++)
        payloads[i] = VoronoiPayload<PointT>(this->radiuses[i], this->all_CM[i]);

    PointsExchangeResult<PointT, VoronoiPayload<PointT>> exchangeResult = this->pointsManager->update(previousPoints, weights, payloads, allIndices);

    this->allMyPoints = std::move(exchangeResult.newPoints);
    this->radiuses.resize(exchangeResult.newPayloads.size());
    this->all_CM.resize(exchangeResult.newPayloads.size());
    for(size_t i = 0; i < exchangeResult.newPayloads.size(); i++)
    {
        this->radiuses[i] = exchangeResult.newPayloads[i].radius;
        this->all_CM[i] = exchangeResult.newPayloads[i].CM;
    }
    this->sentprocs_ = std::move(exchangeResult.sentProcessors);
    this->sentpoints_ = std::move(exchangeResult.sentIndicesToProcessors);
    this->self_index_ = std::move(exchangeResult.indicesToSelf);
    this->allPointsWeights = std::move(exchangeResult.newWeights);

    this->MockMesh();
}

#endif // MADVORO_WITH_MPI

template <typename PointT>
void Voronoi3D<PointT>::SetPeriodicBoundaries(bool x, bool y, bool z)
{
    PointT L = this->ur_ - this->ll_;
    if(x && !(L.x > typename PointT::coord_type(0)))
    {
        throw MadVoro::Exception::InvalidArgumentException("SetPeriodicBoundaries: invalid x periodic axis length");
    }
    if(y && !(L.y > typename PointT::coord_type(0)))
    {
        throw MadVoro::Exception::InvalidArgumentException("SetPeriodicBoundaries: invalid y periodic axis length");
    }
    if(z && !(L.z > typename PointT::coord_type(0)))
    {
        throw MadVoro::Exception::InvalidArgumentException("SetPeriodicBoundaries: invalid z periodic axis length");
    }
    this->periodic_[0] = x;
    this->periodic_[1] = y;
    this->periodic_[2] = z;
}

template <typename PointT>
std::array<bool, 3> Voronoi3D<PointT>::GetPeriodicBoundaries() const
{
    return this->periodic_;
}

template <typename PointT>
bool Voronoi3D<PointT>::HasPeriodicBoundaries() const
{
    return this->periodic_[0] || this->periodic_[1] || this->periodic_[2];
}

template <typename PointT>
void Voronoi3D<PointT>::WrapPeriodicPoint(PointT &p) const
{
    if(this->periodic_[0])
    {
        p.x = WrapPeriodicScalar<PointT>(p.x, this->ll_.x, this->ur_.x);
    }
    if(this->periodic_[1])
    {
        p.y = WrapPeriodicScalar<PointT>(p.y, this->ll_.y, this->ur_.y);
    }
    if(this->periodic_[2])
    {
        p.z = WrapPeriodicScalar<PointT>(p.z, this->ll_.z, this->ur_.z);
    }
}

template <typename PointT>
PointT Voronoi3D<PointT>::WrapPeriodicPoint(const PointT &p) const
{
    PointT q = p;
    WrapPeriodicPoint(q);
    return q;
}

template <typename PointT>
bool Voronoi3D<PointT>::IsPeriodicImage(size_t delaunayIndex) const
{
    if(delaunayIndex >= this->periodicImageTranslation_.size())
    {
        return false;
    }
    const PointT &translation = this->periodicImageTranslation_[delaunayIndex];
    return translation.x != typename PointT::coord_type(0) || translation.y != typename PointT::coord_type(0) || translation.z != typename PointT::coord_type(0);
}

template <typename PointT>
const PointT &Voronoi3D<PointT>::GetPeriodicImageTranslation(size_t delaunayIndex) const
{
    static const PointT zero;
    if(delaunayIndex >= this->periodicImageTranslation_.size())
    {
        return zero;
    }
    return this->periodicImageTranslation_[delaunayIndex];
}

template <typename PointT>
size_t Voronoi3D<PointT>::ResolvePeriodicImageIndex(size_t meshIndex) const
{
    if(meshIndex < this->Norg_)
    {
        return meshIndex;
    }
    if(meshIndex >= this->del_.points_.size() || !this->IsPeriodicImage(meshIndex) || this->myPointsTree == nullptr)
    {
        return meshIndex;
    }
    if(this->periodicImagePhysical_.size() != this->del_.points_.size())
    {
        this->periodicImagePhysical_.assign(this->del_.points_.size(), std::numeric_limits<std::size_t>::max());
    }
    if(meshIndex < this->periodicImagePhysical_.size())
    {
        std::size_t &cached = this->periodicImagePhysical_[meshIndex];
        if(cached == std::numeric_limits<std::size_t>::max())
        {
            PointT unwrapped = this->del_.points_[meshIndex];
            const PointT &translation = this->periodicImageTranslation_[meshIndex];
            unwrapped.x -= translation.x;
            unwrapped.y -= translation.y;
            unwrapped.z -= translation.z;
            PointT wrapped = unwrapped;
            this->WrapPeriodicPoint(wrapped);
            cached = this->myPointsTree->closestPoint(wrapped).getIndex();
        }
        if(cached < this->Norg_)
        {
            return cached;
        }
    }
    return meshIndex;
}

template <typename PointT>
bool Voronoi3D<PointT>::IsPeriodicFace(size_t faceIdx) const
{
    if(!this->HasPeriodicBoundaries() || faceIdx >= 6)
    {
        return false;
    }
    int axis = GetBoxFaceAxis(faceIdx);
    return this->periodic_[axis];
}

template <typename PointT>
PointT Voronoi3D<PointT>::InferPeriodicTranslation(const PointT &p) const
{
    PointT translation;
    PointT L = this->ur_ - this->ll_;
    if(this->periodic_[0])
    {
        if(p.x < this->ll_.x)
        {
            translation.x = -L.x;
        }
        else if(p.x >= this->ur_.x)
        {
            translation.x = L.x;
        }
    }
    if(this->periodic_[1])
    {
        if(p.y < this->ll_.y)
        {
            translation.y = -L.y;
        }
        else if(p.y >= this->ur_.y)
        {
            translation.y = L.y;
        }
    }
    if(this->periodic_[2])
    {
        if(p.z < this->ll_.z)
        {
            translation.z = -L.z;
        }
        else if(p.z >= this->ur_.z)
        {
            translation.z = L.z;
        }
    }
    return translation;
}

template <typename PointT>
void Voronoi3D<PointT>::BuildExtraTracked(const std::vector<PointT> &pts)
{
    const size_t first = this->del_.points_.size();
    this->del_.BuildExtra(pts);
    this->periodicImageTranslation_.resize(this->del_.points_.size(), PointT());
    for(size_t j = 0; j < pts.size(); ++j)
    {
        this->periodicImageTranslation_[first + j] = this->InferPeriodicTranslation(pts[j]);
    }
}

/**
 * \author Maor Mizrachi
 * \brief Gets a point, its radius, a box and the normals to the box's faces, and returns the faces indices that the sphere (around `point`, in the given `radius`) intersects
*/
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

template <typename PointT>
void Voronoi3D<PointT>::UpdateCMs(void)
{
    // first, calculate CM for active local points
    #ifdef MADVORO_GEOMETRY_TIMING
        const auto momentsStart = std::chrono::high_resolution_clock::now();
    #endif // MADVORO_GEOMETRY_TIMING
    if(flatVoronoi_.CellCount() != Norg_)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D: cell moments need the tessellation of this build");
        eo.addEntry("cells in tessellation", flatVoronoi_.CellCount());
        eo.addEntry("Norg", Norg_);
        throw eo;
    }
    if(Norg_ > 0)
        Geometry::ComputeCellMoments(flatMesh_, flatVoronoi_);
    {
        const VOLT::vector<double> &cellVolume = flatVoronoi_.cellVolume;
        const VOLT::vector<Geometry::FlatPoint> &cellCM = flatVoronoi_.cellCM;
        VOLT::HostParallelFor("madvoro.build.cells", Norg_, [&](std::size_t c)
        {
            volume_[c] = cellVolume[c];
            CM_[c] = PointT(cellCM[c].x, cellCM[c].y, cellCM[c].z);
        });
    }
    #ifdef MADVORO_GEOMETRY_TIMING
    {
        int timingRank = 0;
        #ifdef MADVORO_WITH_MPI
            MPI_Comm_rank(MPI_COMM_WORLD, &timingRank);
        #endif // MADVORO_WITH_MPI
        if(timingRank == 0)
            std::cout << "Time for cell moments: " << std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - momentsStart).count() << " seconds" << std::endl;
    }
    #endif // MADVORO_GEOMETRY_TIMING
    // the cells behind rigid boundary faces mirror their real neighbor
    size_t FaceNeighborsSize = FaceNeighbors_.size();
    for(std::size_t i = 0; i < FaceNeighborsSize; ++i)
    {
        if(this->BoundaryFace(i))
        {
            const std::pair<std::size_t, std::size_t> &neighbors = FaceNeighbors_[i];
            const std::size_t real = (neighbors.first >= Norg_) ? neighbors.second : neighbors.first;
            const std::size_t other = (neighbors.first >= Norg_) ? neighbors.first : neighbors.second;
            CM_[other] = Geometry::MirroredCM(del_.points_[neighbors.first], del_.points_[neighbors.second], CM_[real],
                                              tetra_centers_[PointsInFace_[i][0]]);
        }
    }

    this->SyncPartialBuildData(this->CM_, this->all_CM);
    this->ShiftPeriodicImageCMs();
}

/**
 * \brief The centroids of the periodic images: their cells' centroids (SyncPartialBuildData
 * gives the images it knows them), moved by the images' translations.
*/
template <typename PointT>
void Voronoi3D<PointT>::ShiftPeriodicImageCMs(void)
{
    if(this->HasPeriodicBoundaries())
    {
        // SyncPartialBuildData only fills extended points that are registered as active points or that
        // arrive as MPI ghosts. Repartitioning rebuilds periodic images of local cells outside both of
        // those sets, so their centroids are still at their default value here and have to be taken
        // from the pre-image before the periodic shift is applied.
        std::vector<bool> filledBySync(this->CM_.size(), false);
        const AllPointsMap &indicesInAllPoints = this->GetIndicesInAllPoints();
        for(size_t i = this->Norg_; i < this->CM_.size(); ++i)
        {
            filledBySync[i] = (indicesInAllPoints.find(i) != indicesInAllPoints.cend());
        }
#ifdef MADVORO_WITH_MPI
        for(const std::vector<size_t> &ghostIndices : this->Nghost_)
        {
            for(size_t ghostIndex : ghostIndices)
            {
                if(ghostIndex < filledBySync.size())
                {
                    filledBySync[ghostIndex] = true;
                }
            }
        }
#endif // MADVORO_WITH_MPI
        for(size_t i = this->Norg_; i < this->CM_.size(); ++i)
        {
            if(!this->IsPeriodicImage(i))
            {
                continue;
            }
            if(!filledBySync[i])
            {
                const size_t physical = this->ResolvePeriodicImageIndex(i);
                if(physical < this->Norg_)
                {
                    this->CM_[i] = this->CM_[physical];
                }
            }
            this->CM_[i] = this->CM_[i] + this->periodicImageTranslation_[i];
        }
    }
}

template <typename PointT>
void Voronoi3D<PointT>::UpdateRadiuses(const std::vector<PointT> &points)
{
    size_t const N = this->indicesInAllMyPoints.size();
    for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
    {
        const size_t &pointIndexOnBuild = indices.first;
        const PointT &point = points[pointIndexOnBuild];
        size_t pointIndexAmongAll = indices.second; 
        if(this->radiuses[pointIndexAmongAll] <= 0)
        {
            // point does not have a radius from a previous timestep. Initialize a radius
            if(N > 1)
                this->radiuses[pointIndexAmongAll] = this->allMyPointsTree->closestPointDistance(point, false); // todo second closest
            else
                this->radiuses[pointIndexAmongAll] = abs(this->ll_ - this->ur_);
        }
    }
}

template <typename PointT>
void Voronoi3D<PointT>::UpdateRangeFinder()
{
    if(this->sharedRangeFinder_ != nullptr)
    {
        // a thread subdomain
        this->rangeFinder = this->sharedRangeFinder_;
        return;
    }
    this->rangeFinder = std::make_shared<OctTreeFinder<PointT>>(this->allMyPointsTree.get(), this->allMyPoints);
    // if(this->rangeFinder.get() == nullptr)
    // {
    //     //BruteForceFinder rangeFinder(this->del_.points_.begin(), this->del_.points_.begin() + this->Norg_);
    //     //RangeTreeFinder rangeFinder(this->del_.points_.begin(), this->del_.points_.begin() + this->Norg_);
    //     this->rangeFinder = std::make_shared<RangeFinder>(this->allMyPoints.begin(), this->allMyPoints.end(), this->ll_, this->ur_);
    //     //KDTreeFinder rangeFinder(this->del_.points_.begin(), this->del_.points_.begin() + this->Norg_, this->ll_, this->ur_);
    //     //GroupRangeTreeFinder<256> rangeFinder(this->del_.points_.begin(), this->del_.points_.begin() + this->Norg_);
    // }
    // else
    // {
    //     // there are three steps:
    //     /*
    //     1. test which points from the  last timestep that might have changed.
    //     These are the active points from last time step (the points in `indicesInAllMyPoints`),
    //     and the REAL ghost points.
    //     */
    //      // todo: this part should not happen here (since this function is running after the exchange)
    //     std::vector<size_t> pointsToRemove = this->indicesInAllMyPoints;
    //     for(const std::vector<size_t> &ghostPoints : this->real_duplicated_points)
    //     {
    //         pointsToRemove.insert(pointsToRemove.end(), ghostPoints.cbegin(), ghostPoints.cend());
    //     }
    //     /*
    //     2. There are points that I owned in the last timestep, but I don't own anymore in this one. Remove them. 
    //     */
        
    //     /*
    //     3. There are points that I did not own in the last timestep, but I do own now. Add them.
    //     */

    //     std::vector<PointT> pointsToAdd;
    //     // todo
    //     this->rangeFinder->replacePoints();
    // }
}

/**
 * \author Maor Mizrachi
 * \brief Creates a batch for a cycle (iteration) in the ghost points bringing loop
*/
template <typename PointT>
std::pair<std::vector<SmallRangeQueryData<PointT>>, std::vector<BigRangeQueryData<PointT>>> Voronoi3D<PointT>::CreateBatches(boost::container::flat_set<size_t> &smallPoints, boost::container::flat_set<size_t> &largePoints, const boost::container::flat_map<size_t, size_t> &firstLargeIteration, std::vector<double> &currentRadiuses, size_t iterations)
{
    std::vector<SmallRangeQueryData<PointT>> smallQueries;
    std::vector<BigRangeQueryData<PointT>> bigQueries;
    boost::container::flat_set<size_t> tetraToCancel;

    if(iterations == 1)
    {        
        // at first iteration, run an initial query, all the points are small
        for(const size_t &pointIdx : smallPoints)
        {
            const PointT &point = this->del_.points_[pointIdx];
            smallQueries.emplace_back();
            SmallRangeQueryData<PointT> &query = smallQueries.back();
            query.pointIdx = pointIdx;
            query.center = {point.x, point.y, point.z};
            query.radius = currentRadiuses[pointIdx];
            query.maxPointsToGet = RANGE_MAX_POINTS_TO_GET + 1;

            if(currentRadiuses[pointIdx] <= 0)
            {
                MadVoro::Exception::MadVoroException eo("Radius for a certain point is <= 0 (in 'Voronoi3D<PointT>::CreateBatches')");
                eo.addEntry("Point Index", pointIdx);
                eo.addEntry("Its radius", currentRadiuses[pointIdx]);
                throw eo;
            }
        }
    }
    else
    {
        // treat large points
        for(const size_t &pointIdx : largePoints)
        {
            const PointT &point = this->del_.points_[pointIdx];

            // std::cout << "firstLargeIteration.at(pointIdx) is " << firstLargeIteration.at(pointIdx) << std::endl;
            bool askOnlyClose = (iterations == firstLargeIteration.at(pointIdx)); // on the first iteration as large, ask only the close ranks

            for(const size_t &tetraIdx : this->PointTetras_[pointIdx])
            {
                if(not this->del_.tetras_[tetraIdx].checkBig)
                {
                    continue; // tetra does not need to be checked
                }
                const PointT &center = this->tetra_centers_[tetraIdx];
                double radius = this->GetRadius(tetraIdx);
                // from each big tetrahedron, ask each one of the intersecting ranks to give us the closest point it has to our point
                // for a large point queries, if the iteration number is 2, we ask only the near ranks to give their closest point.
                // From the 3rd iteration, we ask all the intersecting ranks to give their closest point.
                if(not askOnlyClose)
                {
                    // do not cancel the tetra if we ask only close
                    tetraToCancel.insert(tetraIdx);
                }
                bigQueries.emplace_back();
                BigRangeQueryData<PointT> &query = bigQueries.back();
                query.pointIdx = pointIdx;
                query.center = {center.x, center.y, center.z};
                query.radius = radius;
                query.originalPoint = {point.x, point.y, point.z};
                query.askOnlyClose = askOnlyClose;
                // add the tetra to the list of tetrahedra to clear (mark as 'not new')
            }
        }

        // treat small points
        for(const size_t &pointIdx : smallPoints)
        {
            // submit one query whichf is a union of the others
            const PointT &point = this->del_.points_[pointIdx];
            double radius = currentRadiuses[pointIdx];
           
            if(currentRadiuses[pointIdx] <= 0)
            {
                MadVoro::Exception::MadVoroException eo("Radius for a certain point is <= 0 (in 'Voronoi3D<PointT>::CreateBatches')");
                eo.addEntry("Point Index", pointIdx);
                eo.addEntry("Point", point);
                eo.addEntry("Current Radius", currentRadiuses[pointIdx]);
                throw eo;
            }

            smallQueries.emplace_back();
            SmallRangeQueryData<PointT> &query = smallQueries.back();
            query.pointIdx = pointIdx;
            query.center = {point.x, point.y, point.z};
            query.radius = radius;
            query.maxPointsToGet = RANGE_MAX_POINTS_TO_GET + 1;
        }
    }

    for(const size_t &tetraIdx : tetraToCancel)
    {
        this->del_.tetras_[tetraIdx].checkBig = false;
    }
    return {smallQueries, bigQueries};
}

/**
 * \author Maor Mizrachi
 * \brief Gets a list of query, and tests for creating mirror points. In the end of this procedure, `mirroredPoints` contains pairs of <faceIdx, pointIdx>, of points that should be mirrored, in relative to which faces
*/
template<typename QueryDataType, typename PointT>
std::vector<std::pair<size_t, size_t>> MirrorPoints(const std::vector<QueryDataType> &queries, const std::vector<Face3D<PointT>> &box, const std::vector<PointT> &normals)
{   
    static_assert(std::is_convertible<QueryDataType*, RangeQueryData<PointT>*>::value, "MirrorPoints: QueryDataType must inherit 'RangeQueryData'");

    std::vector<std::pair<size_t, size_t>> mirroredPoints;
    std::vector<size_t> facesItCuts;
    for(const QueryDataType &query : queries)
    {
        Sphere<PointT> sphere(PointT(query.center), query.radius);
        size_t pointIdx = query.pointIdx;

        CheckToMirror(sphere, box, normals, facesItCuts);

        for(const size_t &faceIdx : facesItCuts)
        {
            mirroredPoints.push_back(std::make_pair(faceIdx, pointIdx));
        }
    }
    return mirroredPoints;
}

template <typename PointT>
void Voronoi3D<PointT>::BringSelfGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                        BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                                        PeriodicIgnoreSets<PointT> &selfIgnorePoints)
{
    std::chrono::high_resolution_clock::time_point start1, end1, start2, end2, start3, end3;

    std::vector<PointT> newPoints;
    {
        start1 = std::chrono::high_resolution_clock::now();
        std::vector<std::vector<size_t>> selfSmallQueriesAnswers = smallRangeAgent.selfBatchAnswer(smallQueries, selfIgnorePoints);
        size_t i = 0;
        for(const std::vector<size_t> &newSmallQueriesPoints : selfSmallQueriesAnswers)
        {
            const SmallRangeQueryData<PointT> &query = smallQueries[i];
            for(const size_t &pointIdxInAll : newSmallQueriesPoints)
            {
                this->indicesInAllMyPoints[this->del_.points_.size() + newPoints.size()] = pointIdxInAll;
                newPoints.push_back(this->allMyPoints[pointIdxInAll] + query.imageTranslation);
            }
            numOfResultsForSmallPoints[query.pointIdx] += newSmallQueriesPoints.size();
            i++;
        }
        end1 = std::chrono::high_resolution_clock::now();
    }
    {
        start2 = std::chrono::high_resolution_clock::now();
        std::vector<std::vector<size_t>> selfBigQueriesAnswers = bigRangeAgent.selfBatchAnswer(bigQueries, selfIgnorePoints);
        size_t i = 0;
        for(const std::vector<size_t> &newBigQueriesPoints : selfBigQueriesAnswers)
        {
            const BigRangeQueryData<PointT> &query = bigQueries[i];
            for(const size_t &pointIdxInAll : newBigQueriesPoints)
            {
                this->indicesInAllMyPoints[this->del_.points_.size() + newPoints.size()] = pointIdxInAll;
                newPoints.push_back(this->allMyPoints[pointIdxInAll] + query.imageTranslation);
            }
            numOfResultsForBigPoints[query.pointIdx] += newBigQueriesPoints.size();
            i++;
        }
        end2 = std::chrono::high_resolution_clock::now();
    }

    start3 = std::chrono::high_resolution_clock::now();
    this->BuildExtraTracked(newPoints);
    end3 = std::chrono::high_resolution_clock::now();
    #ifdef TIMING
        #ifdef MADVORO_WITH_MPI
            rank_t rank;
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            if(rank == 0)
        #endif // MADVORO_WITH_MPI
            {
                std::cout << "Time for small: " << std::chrono::duration<double>(end1 - start1).count() << " seconds" <<
                    ", for large: " << std::chrono::duration<double>(end2 - start2).count() << " seconds" <<
                    ", and Delaunay construction time: " << std::chrono::duration<double>(end3 - start3).count() << " seconds" << std::endl;
            }
    #endif // TIMING
}

/**
 * \brief Records what BringSelfGhostPoints records when every query is certain to
 * come back empty: a zero result count for each queried point, and no new points.
 * Debug builds run the real queries and check that they are indeed empty.
*/
template <typename PointT>
void Voronoi3D<PointT>::RecordEmptySelfAnswers(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                               [[maybe_unused]] BigRangeAgent<PointT> &bigRangeAgent, [[maybe_unused]] SmallRangeAgent<PointT> &smallRangeAgent,
                                               boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                               boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                                               [[maybe_unused]] const PeriodicIgnoreSets<PointT> &selfIgnorePoints)
{
    #ifndef NDEBUG
    {
        PeriodicIgnoreSets<PointT> ignoreCopy = selfIgnorePoints;
        for(const std::vector<size_t> &answer : smallRangeAgent.selfBatchAnswer(smallQueries, ignoreCopy))
            assert(answer.empty());
        for(const std::vector<size_t> &answer : bigRangeAgent.selfBatchAnswer(bigQueries, ignoreCopy))
            assert(answer.empty());
    }
    #endif // NDEBUG
    for(const SmallRangeQueryData<PointT> &query : smallQueries)
    {
        numOfResultsForSmallPoints[query.pointIdx] += 0;
    }
    for(const BigRangeQueryData<PointT> &query : bigQueries)
    {
        numOfResultsForBigPoints[query.pointIdx] += 0;
    }
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    void Voronoi3D<PointT>::BringRemoteGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                        BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints)
    {
        std::chrono::high_resolution_clock::time_point start1, end1, start2, end2;

        std::vector<PointT> newPoints;
        // large points queries
        {
            start1 = std::chrono::high_resolution_clock::now();
            QueryBatchInfo<BigRangeQueryData<PointT>, PointT> bigBatchInfo = bigRangeAgent.runBatch(bigQueries);
            newPoints.reserve(bigBatchInfo.result.size());
            for(const QueryInfo<BigRangeQueryData<PointT>, PointT> &ans : bigBatchInfo.queriesAnswers)
            {
                numOfResultsForBigPoints[ans.data.pointIdx] += ans.finalResults.size();
            }
            newPoints.insert(newPoints.end(), bigBatchInfo.result.begin(), bigBatchInfo.result.end());
            this->SetGhostArray(bigRangeAgent.getRecvProc(), bigRangeAgent.getRecvPoints());
            this->BuildExtraTracked(newPoints);
            end1 = std::chrono::high_resolution_clock::now();
        }
        // small points queries
        {        
            start2 = std::chrono::high_resolution_clock::now();
            QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> smallBatchInfo = smallRangeAgent.runBatch(smallQueries);
            for(const QueryInfo<SmallRangeQueryData<PointT>, PointT> &ans : smallBatchInfo.queriesAnswers)
            {
                numOfResultsForSmallPoints[ans.data.pointIdx] += ans.finalResults.size();
            }
            newPoints.clear();
            newPoints.reserve(smallBatchInfo.result.size());
            newPoints.insert(newPoints.end(), smallBatchInfo.result.begin(), smallBatchInfo.result.end());
            this->SetGhostArray(smallRangeAgent.getRecvProc(), smallRangeAgent.getRecvPoints());
            this->BuildExtraTracked(newPoints);
            end2 = std::chrono::high_resolution_clock::now();
        }    

        #ifdef TIMING
        rank_t rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank == 0)
        {
            std::cout << "Time for small: " << std::chrono::duration<double>(end2 - start2).count() << " seconds" <<
                ", for large: " << std::chrono::duration<double>(end1 - start1).count() << " seconds" << std::endl;
        }
        #endif // TIMING
    }
#endif // MADVORO_WITH_MPI

/**
 * \author Maor Mizrachi
 * \brief Calculates the points for next iteration, and determines each one's type (small or big)
*/
template <typename PointT>
std::pair<boost::container::flat_set<size_t>, boost::container::flat_set<size_t>>
Voronoi3D<PointT>::DetermineNextIterationPoints(size_t iterations,
                                            boost::container::flat_map<size_t, size_t> &firstLargeIteration,
                                            std::vector<double> &currentRadiuses,
                                            const boost::container::flat_map<size_t, size_t> &resultOfSmallPoints,
                                            const boost::container::flat_map<size_t, size_t> &resultOfBigPoints)
{
    boost::container::flat_set<size_t> newSmallPoints, newLargePoints;
    
    // small
    for(const std::pair<size_t, size_t> &pointIdxResult : resultOfSmallPoints)
    {
        const size_t &pointIdxInBuild = pointIdxResult.first;
        size_t pointIdxInAllPoints = this->indicesInAllMyPoints[pointIdxInBuild];
        const size_t &resultSize = pointIdxResult.second;

        // small query                
        if(resultSize > RANGE_MAX_POINTS_TO_GET)
        {
            // the result is too big, we should consider this point as large
            newLargePoints.insert(pointIdxInBuild);
            firstLargeIteration[pointIdxInBuild] = iterations + 1; // the first large iteration for `pointIdx` is the next one
            this->radiuses[pointIdxInAllPoints] = LARGE_POINTS_SHRINK_RADIUS_RATIO * currentRadiuses[pointIdxInBuild];
        }
        else
        {
            double maxRadius = this->GetMaxRadius(pointIdxInBuild);

            if(currentRadiuses[pointIdxInBuild] < 2 * maxRadius)
            {
                // point is not yet done!
                currentRadiuses[pointIdxInBuild] *= RADIUSES_GROWING_FACTOR; // increase radius by 'RADIUSES_GROWING_FACTOR'
                newSmallPoints.insert(pointIdxInBuild);
            }
            else
            {
                // point is finished, set a radius for next iteration
                this->radiuses[pointIdxInAllPoints] = RADIUSES_GROWING_FACTOR * (2 * maxRadius);
            }
        }
    }

    // big
    for(const std::pair<size_t, size_t> &pointIdxResult : resultOfBigPoints)
    {
        const size_t &pointIdx = pointIdxResult.first;
        const size_t &resultSize = pointIdxResult.second;

        // query is large, check if it returned non empty. If yes, we are not yet done
        if((iterations == firstLargeIteration.at(pointIdx)) or (resultSize > 0))
        {
            newLargePoints.insert(pointIdx);
        }
    }

    return std::pair(newSmallPoints, newLargePoints);
}

/**
 * \author Maor Mizrachi
 * \brief The algorithm follows arepro paper (https://www.mpa-garching.mpg.de/~volker/arepo/arepo_paper.pdf), section 2.4.
*/
#ifdef MADVORO_WITH_MPI
template <typename PointT>
    void Voronoi3D<PointT>::BringGhostPointsToBuild(const MPI_Comm &comm)
#else // MADVORO_WITH_MPI
template <typename PointT>
    void Voronoi3D<PointT>::BringGhostPointsToBuild()
#endif // MADVORO_WITH_MPI
{
    int rank = 0, size = 1;
    #ifdef MADVORO_WITH_MPI
    const bool serialMode = (this->pointsManager == nullptr); // TODO: fix - wrong!
    if(!serialMode)
    {
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &size);
    }
    else
    {
        std::cout << "In serial mode" << std::endl;
    }
    #endif // MADVORO_WITH_MPI

    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    this->InitialBoxBuild(box, normals);

    this->periodicImageTranslation_.clear();
    this->periodicImageTranslation_.resize(this->del_.points_.size(), PointT());
    
    boost::container::flat_set<size_t> smallPoints; // indices of 'small' points
    boost::container::flat_set<size_t> largePoints; // indices of 'large' points
    boost::container::flat_map<size_t, size_t> firstLargeIteration;

    size_t totalBigQueries = 0;
    size_t totalSmallQueries = 0;

    std::vector<double> currentRadiuses(this->Norg_, RADIUS_UNINITIALIZED);
    for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
    {
        size_t pointIndexInBuild = indices.first;
        size_t pointIndexInAll = indices.second;
        smallPoints.insert(pointIndexInBuild);
        // largePoints.insert(pointIndexInBuild);
        // firstLargeIteration.insert({pointIndexInBuild, 0});

        if(pointIndexInBuild >= this->Norg_)
        {
            std::cout << "Error: given point index " << pointIndexInBuild << ", while built only with " << this->Norg_ << " points" << std::endl;
        }
        currentRadiuses[pointIndexInBuild] = this->radiuses[pointIndexInAll];
    }

    #ifdef MADVORO_WITH_MPI
    std::vector<int> alreadyRecvProcs;
    std::optional<SentPointsContainer> optPointsContainer;
    if(not serialMode and not this->HasPeriodicBoundaries())
    {
        auto [ghostPointsFromLastBuild, alreadySentPoints1, alreadyRecvPoints1] = this->InitialGhostPointsExchange(comm);
        std::vector<int> alreadySentProcs;
        std::vector<std::vector<size_t>> alreadySentPoints2, alreadyRecvPoints2;
        for(rank_t _rank = 0; _rank < size; _rank++)
        {
            if(alreadySentPoints1[_rank].size() > 0)
            {
                alreadySentProcs.push_back(_rank);
                alreadySentPoints2.emplace_back(std::move(alreadySentPoints1[_rank]));
            }
            if(alreadyRecvPoints1[_rank].size() > 0)
            {
                alreadyRecvProcs.push_back(_rank);
                alreadyRecvPoints2.emplace_back(std::move(alreadyRecvPoints1[_rank]));
            }
        }
        this->SetGhostArray(alreadyRecvProcs, alreadyRecvPoints2);
        this->BuildExtraTracked(ghostPointsFromLastBuild);
        this->R_.resize(this->del_.tetras_.size(), RADIUS_UNINITIALIZED);
        ContainerOps::conditional_shrink(this->R_);
        this->tetra_centers_.resize(this->R_.size());
        ContainerOps::conditional_shrink(this->tetra_centers_);
        this->bigtet_ = SetPointTetras();
        optPointsContainer.emplace(alreadySentProcs, alreadySentPoints2);
    }
    else
    {
        optPointsContainer.emplace();
    }
    SentPointsContainer &pointsContainer = *optPointsContainer;

    // In serial mode: envAgent is null (safe -- only used by talk agent for remote queries,
    // which never fire since sendToSelf=false and size=1).
    const std::shared_ptr<EnvironmentAgent<PointT>> envAgent = serialMode ? nullptr : this->pointsManager->getEnvironmentAgent();
    if(!serialMode && !envAgent)
    {
        throw MadVoro::Exception::MadVoroException("BringGhostPointsToBuild: environment agent is null");
    }
    const MPI_Comm &agentComm = serialMode ? MPI_COMM_SELF : comm;
    BigRangeAgent<PointT> bigRangeAgent(this->rangeFinder.get(), envAgent, pointsContainer, agentComm);
    SmallRangeAgent<PointT> smallRangeAgent(this->rangeFinder.get(), envAgent, pointsContainer, agentComm);
    if(!serialMode)
    {
        voronoi_detail::AnswerSearchesOnThreads(comm, bigRangeAgent, smallRangeAgent);
    }
#else // MADVORO_WITH_MPI
    BigRangeAgent<PointT> bigRangeAgent(this->rangeFinder.get());
    SmallRangeAgent<PointT> smallRangeAgent(this->rangeFinder.get());
#endif // MADVORO_WITH_MPI


    #ifdef MADVORO_WITH_MPI
        MPI_Request finishedReq;
        int I_finished = 0;
    #endif // MADVORO_WITH_MPI
    int finished;

    // Use a set for O(1) lookup instead of O(n) linear search in the loop
    std::set<std::pair<size_t, size_t>> allMirroredSet;

    size_t iterations = 0;

    bool considerOwnPoints = (size == 1) or (this->Norg_ != this->allMyPoints.size()) or this->HasPeriodicBoundaries();
    PeriodicIgnoreSets<PointT> selfIgnorePoints;
    for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
    {
        selfIgnorePoints[ZERO_IMAGE_CODE].insert(indices.second);
    }
    // Without periodic images a self query only returns local points that are not
    // ignored yet. If every local point is already ignored (a full build), the
    // queries cannot return anything, so only their zero result counts are
    // recorded; those counts still decide which points continue to the next round.
    const bool selfQueriesCanFindPoints = this->HasPeriodicBoundaries() or
                                          (selfIgnorePoints[ZERO_IMAGE_CODE].size() < this->allMyPoints.size());

    auto start = std::chrono::high_resolution_clock::now();
    
    START_TIMER_PREEMPTIVE("Main Loop");
    size_t total_new_points = 0;
    while(true) // loop is not really infinite (has 'break')
    {
        auto start_iter = std::chrono::high_resolution_clock::now();
        
        boost::container::flat_map<size_t, size_t> numOfResultsForSmallPoints;
        boost::container::flat_map<size_t, size_t> numOfResultsForBigPoints;
                
        size_t smallPointsNum = smallPoints.size();
        size_t largePointsNum = largePoints.size();
        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
        {
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &smallPointsNum, &smallPointsNum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &largePointsNum, &largePointsNum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
        }
        #endif // MADVORO_WITH_MPI
        iterations++;
        size_t averageGP = this->del_.points_.size();
        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &averageGP, &averageGP, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
        #endif // MADVORO_WITH_MPI

        averageGP /= size;
        totalBigQueries += largePointsNum;
        totalSmallQueries += smallPointsNum;

        if(rank == 0) std::cout << "iteration " << iterations << " (" << smallPointsNum << " small points, " << largePointsNum << " large points, average ghost points: " << averageGP << ")" << std::endl;

        VORONOI_TIMING(start1);
        auto [smallQueries, bigQueries] = this->CreateBatches(smallPoints, largePoints, firstLargeIteration, currentRadiuses, iterations);
        std::vector<std::pair<size_t, size_t>> mirroredPoints = MirrorPoints(smallQueries, box, normals);
        std::vector<std::pair<size_t, size_t>> moreMirroredPoints = MirrorPoints(bigQueries, box, normals);
        mirroredPoints.insert(mirroredPoints.end(), moreMirroredPoints.begin(), moreMirroredPoints.end());
        if(this->HasPeriodicBoundaries())
        {
            std::vector<std::pair<size_t, size_t>> filteredMirrors;
            filteredMirrors.reserve(mirroredPoints.size());
            for(const std::pair<size_t, size_t> &mirrorPair : mirroredPoints)
            {
                if(!this->IsPeriodicFace(mirrorPair.first))
                {
                    filteredMirrors.push_back(mirrorPair);
                }
            }
            mirroredPoints = std::move(filteredMirrors);
            std::vector<SmallRangeQueryData<PointT>> expandedSmallQueries;
            std::vector<BigRangeQueryData<PointT>> expandedBigQueries;
            ExpandPeriodicQueries(smallQueries, this->periodic_, this->ll_, this->ur_, expandedSmallQueries);
            ExpandPeriodicQueries(bigQueries, this->periodic_, this->ll_, this->ur_, expandedBigQueries);
            smallQueries = std::move(expandedSmallQueries);
            bigQueries = std::move(expandedBigQueries);
        }
        for(const SmallRangeQueryData<PointT> &query : smallQueries)
        {
            numOfResultsForSmallPoints[query.pointIdx] = 0;
        }
        for(const BigRangeQueryData<PointT> &query : bigQueries)
        {
            numOfResultsForBigPoints[query.pointIdx] = 0;
        }
        VORONOI_TIMING(end1);

        VORONOI_REPORT_TIMING("Creating batches and mirrors", start1, end1);

        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
        {

            I_finished = (smallQueries.empty() and bigQueries.empty())? 1 : 0;
            MPI_Iallreduce(&I_finished, &finished, 1, MPI_INT, MPI_SUM, comm, &finishedReq);
        }
        else
        {
            finished = (smallQueries.empty() and bigQueries.empty())? 1 : 0;
        }
        #else // MADVORO_WITH_MPI
            finished = (smallQueries.empty() and bigQueries.empty())? 1 : 0;
        #endif // MADVORO_WITH_MPI

        if(considerOwnPoints and selfQueriesCanFindPoints)
        {
            this->BringSelfGhostPoints(bigQueries, smallQueries, bigRangeAgent, smallRangeAgent, numOfResultsForBigPoints, numOfResultsForSmallPoints, selfIgnorePoints);
        }
        else if(considerOwnPoints)
        {
            this->RecordEmptySelfAnswers(bigQueries, smallQueries, bigRangeAgent, smallRangeAgent, numOfResultsForBigPoints, numOfResultsForSmallPoints, selfIgnorePoints);
        }

        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
            this->BringRemoteGhostPoints(bigQueries, smallQueries, bigRangeAgent, smallRangeAgent, numOfResultsForBigPoints, numOfResultsForSmallPoints);
        #endif // MADVORO_WITH_MPI

        auto start2 = std::chrono::high_resolution_clock::now();
        std::vector<PointT> newPoints;
        newPoints.reserve(mirroredPoints.size());
        for(const std::pair<size_t, size_t> &pairFacePoint : mirroredPoints)
        {
            // check if we have already mirrored this point with this face - O(log n) lookup
            if(allMirroredSet.find(pairFacePoint) == allMirroredSet.end())
            {
                allMirroredSet.insert(pairFacePoint); // remember we mirrored this point with this face
                newPoints.push_back(MirrorPoint(box[pairFacePoint.first], this->del_.points_[pairFacePoint.second]));
            }
        }
        this->BuildExtraTracked(newPoints);
        auto end2 = std::chrono::high_resolution_clock::now();

        #ifdef TIMING
        if(rank == 0)
        {
            std::cout << "Time for building mirrors: " << std::chrono::duration<double>(end2 - start2).count() << " seconds" << std::endl;
        }
        #endif // TIMING

        auto start3 = std::chrono::high_resolution_clock::now();

        this->R_.resize(this->del_.tetras_.size(), RADIUS_UNINITIALIZED);
        ContainerOps::conditional_shrink(this->R_);
        // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
        this->tetra_centers_.resize(this->R_.size());
        ContainerOps::conditional_shrink(this->tetra_centers_);
        this->bigtet_ = SetPointTetras();

        auto end3 = std::chrono::high_resolution_clock::now();
        
        #ifdef TIMING
        if(rank == 0)
        {
            std::cout << "Time for calculating tetras: " << std::chrono::duration<double>(end3 - start3).count() << " seconds" << std::endl;
        }
        #endif // TIMING

        size_t new_points = 0;
        #ifdef MADVORO_WITH_MPI        
        if (!serialMode)
        {
            size_t new_points_until_now = std::accumulate(this->Nghost_.cbegin(), this->Nghost_.cend(), 0, [](const size_t &a, const std::vector<size_t> &b){return a + b.size();});
            new_points = new_points_until_now - total_new_points;
            total_new_points = new_points_until_now;
            MPI_Allreduce(MPI_IN_PLACE, &new_points, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
        }
        #else // MADVORO_WITH_MPI
            new_points = newPoints.size();
        #endif // MADVORO_WITH_MPI

        auto end_iter = std::chrono::high_resolution_clock::now();

        if(rank == 0) std::cout << "added new points: " << new_points << ", total time: " << std::chrono::duration<double>(end_iter - start_iter).count() << std::endl;

        std::tie(smallPoints, largePoints) = this->DetermineNextIterationPoints(iterations, firstLargeIteration, currentRadiuses, numOfResultsForSmallPoints, numOfResultsForBigPoints);

        // #ifdef MADVORO_WITH_MPI
        //     std::tie(smallPoints, largePoints) = this->DetermineNextIterationPoints(iterations, firstLargeIteration, currentRadiuses, selfSmallQueriesAnswers, selfBigQueriesAnswers, smallBatchInfo.queriesAnswers, bigBatchInfo.queriesAnswers);
        // #else // MADVORO_WITH_MPI
        // #endif // MADVORO_WITH_MPI

        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
            MPI_Wait(&finishedReq, MPI_STATUS_IGNORE);
        #endif // MADVORO_WITH_MPI

        if(finished == size)
        {
            break;
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    if(rank == 0)
    {
        std::cout << "Time for bringing ghosts: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    if(rank == 0)
    {
        std::cout << "Total small queries: " << totalSmallQueries << ", total big queries: " << totalBigQueries << std::endl;
    }
    
    START_TIMER_PREEMPTIVE("Organizing sent/recv and ghosts arrays");
    #ifdef MADVORO_WITH_MPI   
    if (!serialMode)
    {     
        const std::vector<std::vector<size_t>> &sentPoints = pointsContainer.getSentData();
        const std::vector<int> &sentProc = pointsContainer.getSentProc();

        // calculate this->duplicated_points_
        this->UpdateDuplicatedPoints(sentProc, sentPoints);
        // remove whomever that does not appear both in my sent vector and receive vector (because if one appears in only one, it means that we either sent it a point, or received one, but has no used of it at all (otherwise it would require a symetric call))
        // this->EnsureSymmetry(sentProc, {alreadyRecvProcs, smallRangeAgent.getRecvProc(), bigRangeAgent.getRecvProc()});    // todo: uncomment
        this->EnsureSymmetry(sentProc, {alreadyRecvProcs, smallRangeAgent.getRecvProc(), bigRangeAgent.getRecvProc()});    
    }
    #endif // MADVORO_WITH_MPI
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    vector<vector<std::size_t>> &Voronoi3D<PointT>::GetGhostIndeces(void)
    {
        return Nghost_;
    }
#endif // MADVORO_WITH_MPI

template <typename PointT>
std::pair<PointT, PointT> Voronoi3D<PointT>::GetBoxCoordinates(void) const
{
    return std::pair<PointT, PointT>(ll_, ur_);
}

template <typename PointT>
void Voronoi3D<PointT>::ShrinkToFit(void)
{
    PointTetras_.shrink_to_fit();
    R_.shrink_to_fit();
    tetra_centers_.shrink_to_fit();
    FacesInCell_.shrink_to_fit();
    PointsInFace_.shrink_to_fit();
    FaceNeighbors_.shrink_to_fit();
    all_CM.shrink_to_fit();
    CM_.shrink_to_fit();
    Face_CM_.shrink_to_fit();
    volume_.shrink_to_fit();
    area_.shrink_to_fit();
    allMyPoints.shrink_to_fit();
    allPointsWeights.shrink_to_fit();
    radiuses.shrink_to_fit();
    periodicImageTranslation_.shrink_to_fit();
    periodicImagePhysical_.shrink_to_fit();
    del_.ShrinkToFit();
#ifdef MADVORO_WITH_MPI
    sentprocs_.shrink_to_fit();
    for(auto &v : sentpoints_) v.shrink_to_fit();
    sentpoints_.shrink_to_fit();
    duplicatedprocs_.shrink_to_fit();
    for(auto &v : duplicated_points_) v.shrink_to_fit();
    duplicated_points_.shrink_to_fit();
    real_duplicated_proc.shrink_to_fit();
    for(auto &v : real_duplicated_points) v.shrink_to_fit();
    real_duplicated_points.shrink_to_fit();
    for(auto &v : Nghost_) v.shrink_to_fit();
    Nghost_.shrink_to_fit();
    self_index_.shrink_to_fit();
#endif
}

template <typename PointT>
void Voronoi3D<PointT>::ReleaseMemory(void)
{
    ContainerOps::release_container_memory(PointTetras_);
    ContainerOps::release_container_memory(R_);
    ContainerOps::release_container_memory(tetra_centers_);
    ContainerOps::release_container_memory(FacesInCell_);
    ContainerOps::release_container_memory(PointsInFace_);
    ContainerOps::release_container_memory(FaceNeighbors_);
    ContainerOps::release_container_memory(all_CM);
    ContainerOps::release_container_memory(CM_);
    ContainerOps::release_container_memory(Face_CM_);
    ContainerOps::release_container_memory(volume_);
    ContainerOps::release_container_memory(area_);
    ContainerOps::release_container_memory(box_faces_);
    ContainerOps::release_container_memory(allMyPoints);
    ContainerOps::release_container_memory(allPointsWeights);
    ContainerOps::release_container_memory(radiuses);
    ContainerOps::release_container_memory(indicesInAllMyPoints);
    ContainerOps::release_container_memory(periodicImageTranslation_);
    del_.ReleaseMemory();
#ifdef MADVORO_WITH_MPI
    ContainerOps::release_container_memory(sentprocs_);
    ContainerOps::release_container_memory(sentpoints_);
    ContainerOps::release_container_memory(duplicatedprocs_);
    ContainerOps::release_container_memory(duplicated_points_);
    ContainerOps::release_container_memory(real_duplicated_proc);
    ContainerOps::release_container_memory(real_duplicated_points);
    ContainerOps::release_container_memory(Nghost_);
    ContainerOps::release_container_memory(self_index_);
#endif
}

template <typename PointT>
void Voronoi3D<PointT>::BuildNoBox(vector<PointT> const &points, vector<vector<PointT>> const &ghosts, vector<size_t> toduplicate)
{
    assert(points.size() > 0);
    // Clear data
    PointTetras_.clear();
    R_.clear();
    R_.reserve(points.size());
    tetra_centers_.clear();
    tetra_centers_.reserve(points.size() * 7);
    del_.Clean();
    // Voronoi Data
    FacesInCell_.clear();
    PointsInFace_.clear();
    FaceNeighbors_.clear();
    CM_.clear();
    Face_CM_.clear();
    volume_.clear();
    area_.clear();
    Norg_ = points.size();
    #ifdef MADVORO_WITH_MPI
        duplicatedprocs_.clear();
        duplicated_points_.clear();
        Nghost_.clear();
    #endif // MADVORO_WITH_MPI

    std::vector<size_t> order = HilbertOrder3D(points);

    del_.Build(points, ur_, ll_, order);

    for (size_t i = 0; i < ghosts.size(); ++i)
    {
        del_.BuildExtra(ghosts[i]);
    }
    vector<std::pair<size_t, size_t>> duplicate(6);
    for (size_t j = 0; j < toduplicate.size(); ++j)
    {
        for (size_t i = 0; i < 6; ++i)
            duplicate[i] = std::pair<size_t, size_t>(i, toduplicate[j]);
        vector<vector<size_t>> past_duplicates;
        vector<PointT> extra_points = CreateBoundaryPoints(duplicate, past_duplicates);
        del_.BuildExtra(extra_points);
    }

    R_.resize(del_.tetras_.size());
    ContainerOps::conditional_shrink(R_);
    // std::fill(R_.begin(), R_.end(), RADIUS_UNINITIALIZED);
    tetra_centers_.resize(R_.size());
    ContainerOps::conditional_shrink(tetra_centers_);
    bigtet_ = SetPointTetras();

    CM_.resize(Norg_);
    ContainerOps::conditional_shrink(CM_);
    volume_.resize(Norg_, 0);
    ContainerOps::conditional_shrink(volume_);
    // Create Voronoi
    BuildVoronoi(order);

    if(flatVoronoi_.CellCount() != Norg_)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D: cell moments need the tessellation of this build");
        eo.addEntry("cells in tessellation", flatVoronoi_.CellCount());
        eo.addEntry("Norg", Norg_);
        throw eo;
    }
    if(Norg_ > 0)
        Geometry::ComputeCellMoments(flatMesh_, flatVoronoi_);
    {
        const VOLT::vector<double> &cellVolume = flatVoronoi_.cellVolume;
        const VOLT::vector<Geometry::FlatPoint> &cellCM = flatVoronoi_.cellCM;
        VOLT::HostParallelFor("madvoro.build.cells", Norg_, [&](std::size_t c)
        {
            volume_[c] = cellVolume[c];
            CM_[c] = PointT(cellCM[c].x, cellCM[c].y, cellCM[c].z);
        });
    }
    CM_.resize(del_.points_.size());
    ContainerOps::conditional_shrink(CM_);
    for (std::size_t i = 0; i < FaceNeighbors_.size(); ++i)
    {
        if (BoundaryFace(i))
        {
            const std::pair<std::size_t, std::size_t> &neighbors = FaceNeighbors_[i];
            const std::size_t real = (neighbors.first >= Norg_) ? neighbors.second : neighbors.first;
            const std::size_t other = (neighbors.first >= Norg_) ? neighbors.first : neighbors.second;
            CM_[other] = Geometry::MirroredCM(del_.points_[neighbors.first], del_.points_[neighbors.second], CM_[real],
                                              tetra_centers_[PointsInFace_[i][0]]);
        }
    }
}

template <typename PointT>
void Voronoi3D<PointT>::BuildPartially(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild)
{
    const std::vector<PointT> activePoints = this->PreparePartialBuild(allPoints, indicesToBuild);
    if(this->UsesThreadSubdomains())
    {
        this->BuildFromThreadSubdomains(false);
        return;
    }
    const std::vector<size_t> order = this->BuildPartialDelaunay(activePoints);

    #ifdef MADVORO_WITH_MPI
        this->BringGhostPointsToBuild(MPI_COMM_SELF);
    #else // MADVORO_WITH_MPI
        this->BringGhostPointsToBuild(); 
    #endif // MADVORO_WITH_MPI

    this->FinishPartialBuild(order);
}

/**
 * \brief The start of a partial build: the points of this build (`indicesToBuild` of
 * `allPoints`, returned), and the cleared tessellation.
*/
template <typename PointT>
std::vector<PointT> Voronoi3D<PointT>::PreparePartialBuild(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild)
{
    if(this->radiuses.size() < allPoints.size())
    {
        this->radiuses.resize(allPoints.size(), RADIUS_UNINITIALIZED);
    }
    
    if(this->all_CM.size() < allPoints.size())
    {
        this->all_CM.resize(allPoints.size());
    }
    
    this->allMyPoints = allPoints;
    // this->radiuses.resize(allPoints.size(), RADIUS_UNINITIALIZED);
    std::vector<PointT> activePoints = MadVoro::ContainerOps::VectorValues(allPoints, indicesToBuild);
    
    size_t pointsCounter = 0;
    this->indicesInAllMyPoints = AllPointsMap();
    for(const size_t &pointIdx : indicesToBuild)
    {
        this->indicesInAllMyPoints[pointsCounter] = pointIdx;
        pointsCounter++;
    }

    this->BuildInitialize(activePoints.size());
    return activePoints;
}

/**
 * \brief The Delaunay of a partial build's points, and what its ghost search needs: the
 * trees of the points, the points' radii, and the range finder. Returns the points'
 * Hilbert order.
*/
template <typename PointT>
std::vector<size_t> Voronoi3D<PointT>::BuildPartialDelaunay(const std::vector<PointT> &activePoints)
{
    // Norg_ = points.size();
    // // Clear data
    // PointTetras_.clear();
    // R_.clear();
    // R_.reserve(this->Norg_ * 11);
    // tetra_centers_.clear();
    // tetra_centers_.reserve(this->Norg_ * 11);
    // // Voronoi Data
    // FacesInCell_.clear();
    // PointsInFace_.clear();
    // FaceNeighbors_.clear();
    // CM_.clear();
    // Face_CM_.clear();
    // volume_.clear();
    // area_.clear();
    // Nghost_.clear();

    std::chrono::high_resolution_clock::time_point start, end;
    start = std::chrono::high_resolution_clock::now();
    
    std::vector<size_t> order = HilbertOrder3D(activePoints);

    // build delaunay
    if(not activePoints.empty())
    {
        std::pair<PointT, PointT> bounding_box = std::make_pair(activePoints[0], activePoints[0]);
        for(const PointT &point : activePoints)
        {
            bounding_box.first.x = std::min(bounding_box.first.x, point.x);
            bounding_box.second.x = std::max(bounding_box.second.x, point.x);
            bounding_box.first.y = std::min(bounding_box.first.y, point.y);
            bounding_box.second.y = std::max(bounding_box.second.y, point.y);
            bounding_box.first.z = std::min(bounding_box.first.z, point.z);
            bounding_box.second.z = std::max(bounding_box.second.z, point.z);
        }

        bounding_box.first.x = std::min(bounding_box.first.x, this->ll_.x);
        bounding_box.first.y = std::min(bounding_box.first.y, this->ll_.y);
        bounding_box.first.z = std::min(bounding_box.first.z, this->ll_.z);
        bounding_box.second.x = std::max(bounding_box.second.x, this->ur_.x);
        bounding_box.second.y = std::max(bounding_box.second.y, this->ur_.y);
        bounding_box.second.z = std::max(bounding_box.second.z, this->ur_.z);
        
        // performs internal tesselation:
        // std::cout << "checking duplications..." << std::endl;
        // reportDuplications(new_points);
        // order = HilbertOrder3D(activePoints);
        
        // initial build for the points
        this->del_.Build(activePoints, bounding_box.second, bounding_box.first, order);    
    }        
    // updates the radiuses array of the tetrahedra, as well as the lists for each point what tetras it belongs to
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();
    
    end = std::chrono::high_resolution_clock::now();
    if(not this->IsThreadSubdomain())
        std::cout << "Time for initial build: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;

    start = std::chrono::high_resolution_clock::now();
    if(this->sharedPointsTree_ != nullptr)
    {
        this->allMyPointsTree = this->sharedPointsTree_;
    }
    else
    {
        this->allMyPointsTree = std::make_shared<OctTree<IVec>>(IVec(this->ll_, std::numeric_limits<size_t>::max()),
                                                                        IVec(this->ur_, std::numeric_limits<size_t>::max()));
        size_t allPointsNum = this->allMyPoints.size();
        for(size_t pointIdx = 0; pointIdx < allPointsNum; pointIdx++)
        {
            const PointT &point = this->allMyPoints[pointIdx];
            this->allMyPointsTree->insert(IVec(point.x, point.y, point.z, pointIdx));
        }
    }

    if(this->allMyPoints.size() == activePoints.size())
    {
        // not a real parital build
        this->myPointsTree = this->allMyPointsTree;
    }
    else if(this->sharedPointsTree_ == nullptr) // (a thread subdomain does not search its own points)
    {
        this->myPointsTree = std::make_shared<OctTree<IVec>>(IVec(this->ll_, std::numeric_limits<size_t>::max()),
                                                                        IVec(this->ur_, std::numeric_limits<size_t>::max()));
        for(size_t pointIdx = 0; pointIdx < this->Norg_; pointIdx++)
        {
            const PointT &point = activePoints[pointIdx];
            this->myPointsTree->insert(IVec(point.x, point.y, point.z, pointIdx));
        }
    }

    this->UpdateRadiuses(activePoints);

    this->UpdateRangeFinder();
    
    end = std::chrono::high_resolution_clock::now();

    if(not this->IsThreadSubdomain())
        std::cout << "Time for data structures initialization: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    return order;
}

/**
 * \brief The end of a partial build, after its ghost search: the tessellation.
*/
template <typename PointT>
void Voronoi3D<PointT>::FinishPartialBuild(const std::vector<size_t> &order)
{
    // vector<std::pair<std::size_t, std::size_t>> ghost_index = SerialFirstIntersections();
    // vector<vector<size_t>> past_duplicates;
    // vector<PointT> extra_points = CreateBoundaryPoints(ghost_index, past_duplicates);

    // del_.BuildExtra(extra_points);

    // R_.resize(del_.tetras_.size());
    // std::fill(R_.begin(), R_.end(), RADIUS_UNINITIALIZED);
    // tetra_centers_.resize(R_.size());
    // bigtet_ = SetPointTetras(PointTetras_, Norg_, del_.tetras_, del_.empty_tetras_);
    // ghost_index = SerialFindIntersections(true);
    // extra_points = CreateBoundaryPoints(ghost_index, past_duplicates);
    // del_.BuildExtra(extra_points);

    // R_.resize(del_.tetras_.size());
    // std::fill(R_.begin(), R_.end(), RADIUS_UNINITIALIZED);
    // tetra_centers_.resize(R_.size());
    // bigtet_ = SetPointTetras(PointTetras_, Norg_, del_.tetras_, del_.empty_tetras_);
    // ghost_index = SerialFindIntersections(false);
    // extra_points = CreateBoundaryPoints(ghost_index, past_duplicates);
    // del_.BuildExtra(extra_points);
    // bigtet_ = SetPointTetras(PointTetras_, Norg_, del_.tetras_, del_.empty_tetras_);

    // std::vector<std::pair<size_t, size_t>>().swap(ghost_index);
    // std::vector<std::vector<size_t>>().swap(past_duplicates);
    // std::vector<PointT>().swap(extra_points);

    CM_.resize(del_.points_.size());
    ContainerOps::conditional_shrink(CM_);
    volume_.resize(Norg_);
    ContainerOps::conditional_shrink(volume_);

    // Create Voronoi
    BuildVoronoi(order);

    this->UpdateCMs();
}

/**
 * \brief Whether this build is built from thread subdomains: they are asked for (any
 * build: full or partial, with or without periodic boundaries).
*/
template <typename PointT>
bool Voronoi3D<PointT>::UsesThreadSubdomains(void) const
{
    return this->threadSubdomainCount_ > 0;
}

/**
 * \brief Says once that thread subdomains were asked for but a load balance switch of a
 * periodic box rebuilds as one domain.
*/
template <typename PointT>
void Voronoi3D<PointT>::ReportUnusedThreadSubdomains(void)
{
    if(this->threadSubdomainCount_ == 0 or this->reportedUnusedSubdomains_)
        return;
    this->reportedUnusedSubdomains_ = true;
    int rank = 0;
    #ifdef MADVORO_WITH_MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    #endif // MADVORO_WITH_MPI
    if(rank == 0)
    {
        std::cout << "MadVoro: " << this->threadSubdomainCount_ << " thread subdomains were asked for, but a load balance "
                  << "switch of a periodic box rebuilds each rank as one domain" << std::endl;
    }
}

/**
 * \brief A thread subdomain's ghost search between its rounds: the state of
 * BringGhostPointsToBuild's loop.
*/
template <typename PointT>
struct Voronoi3D<PointT>::SubdomainGhostSearch
{
    SubdomainGhostSearch(const RangeFinder<PointT> *rangeFinder, const RangeFinder<PointT> *imageFinder)
        #ifdef MADVORO_WITH_MPI
            : bigAgent(rangeFinder, nullptr, pointsContainer, MPI_COMM_SELF), smallAgent(rangeFinder, nullptr, pointsContainer, MPI_COMM_SELF),
              imageBigAgent(imageFinder, nullptr, pointsContainer, MPI_COMM_SELF), imageSmallAgent(imageFinder, nullptr, pointsContainer, MPI_COMM_SELF)
        #else // MADVORO_WITH_MPI
            : bigAgent(rangeFinder), smallAgent(rangeFinder), imageBigAgent(imageFinder), imageSmallAgent(imageFinder)
        #endif // MADVORO_WITH_MPI
    {}

    std::vector<size_t> order; // the Hilbert order of the subdomain's points
    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    boost::container::flat_set<size_t> smallPoints, largePoints;
    boost::container::flat_map<size_t, size_t> firstLargeIteration;
    std::vector<double> currentRadiuses;
    PeriodicIgnoreSets<PointT> ignorePoints;
    std::set<std::pair<size_t, size_t>> mirrored;
    size_t iterations = 0;
    // the searches of the current round
    std::vector<SmallRangeQueryData<PointT>> smallQueries;
    std::vector<BigRangeQueryData<PointT>> bigQueries;
    std::vector<std::pair<size_t, size_t>> mirroredPoints;
    boost::container::flat_map<size_t, size_t> smallResults, bigResults;
    // the searches of the current round that reach other ranks (positions in smallQueries
    // and bigQueries), and the points other ranks sent for them (all-points indices)
    std::vector<size_t> otherRankSmall, otherRankBig;
    struct OtherRankAnswer
    {
        bool big;
        size_t query;
        std::vector<size_t> points;
    };
    std::vector<OtherRankAnswer> otherRankAnswers;
    #ifdef MADVORO_WITH_MPI
        // the rank's domain decomposition, when the rank searches other ranks
        std::shared_ptr<EnvironmentAgent<PointT>> envAgent;
        int rank = 0;
        SentPointsContainer pointsContainer; // (unused: a subdomain sends nothing)
    #endif // MADVORO_WITH_MPI
    BigRangeAgent<PointT> bigAgent;
    SmallRangeAgent<PointT> smallAgent;
    // the searches of the box's periodic images, in the rank's points only
    BigRangeAgent<PointT> imageBigAgent;
    SmallRangeAgent<PointT> imageSmallAgent;
};

/**
 * \brief The start of a thread subdomain's build: its Delaunay, and the start of its
 * ghost search (as at the start of BringGhostPointsToBuild).
*/
template <typename PointT>
void Voronoi3D<PointT>::BeginSubdomain(const std::vector<PointT> &points, const std::vector<size_t> &indicesToBuild)
{
    const std::vector<PointT> activePoints = this->PreparePartialBuild(points, indicesToBuild);
    SubdomainGhostSearch &search = *this->subdomainSearch_;
    search.order = this->BuildPartialDelaunay(activePoints);

    search.box.clear();
    search.normals.clear();
    this->InitialBoxBuild(search.box, search.normals);
    this->periodicImageTranslation_.assign(this->del_.points_.size(), PointT());
    search.smallPoints.clear();
    search.largePoints.clear();
    search.firstLargeIteration.clear();
    search.currentRadiuses.assign(this->Norg_, RADIUS_UNINITIALIZED);
    search.ignorePoints = PeriodicIgnoreSets<PointT>();
    for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
    {
        search.smallPoints.insert(indices.first);
        search.currentRadiuses[indices.first] = this->radiuses[indices.second];
        search.ignorePoints[ZERO_IMAGE_CODE].insert(indices.second);
    }
    search.mirrored.clear();
    search.iterations = 0;
}

/**
 * \brief The first part of a round of a thread subdomain's ghost search: its searches
 * and mirrors (as in a round of BringGhostPointsToBuild). Returns whether it searches.
*/
template <typename PointT>
bool Voronoi3D<PointT>::PrepareSubdomainRound(void)
{
    SubdomainGhostSearch &search = *this->subdomainSearch_;
    search.iterations++;
    std::tie(search.smallQueries, search.bigQueries) = this->CreateBatches(search.smallPoints, search.largePoints, search.firstLargeIteration,
                                                                           search.currentRadiuses, search.iterations);
    search.mirroredPoints = MirrorPoints(search.smallQueries, search.box, search.normals);
    const std::vector<std::pair<size_t, size_t>> moreMirroredPoints = MirrorPoints(search.bigQueries, search.box, search.normals);
    search.mirroredPoints.insert(search.mirroredPoints.end(), moreMirroredPoints.begin(), moreMirroredPoints.end());
    if(this->HasPeriodicBoundaries())
    {
        // as in BringGhostPointsToBuild: no mirrors across periodic faces, and each search
        // also searches the periodic images of the box it reaches
        search.mirroredPoints.erase(std::remove_if(search.mirroredPoints.begin(), search.mirroredPoints.end(),
                                                   [this](const std::pair<size_t, size_t> &mirror) { return this->IsPeriodicFace(mirror.first); }),
                                    search.mirroredPoints.end());
        std::vector<SmallRangeQueryData<PointT>> expandedSmallQueries;
        std::vector<BigRangeQueryData<PointT>> expandedBigQueries;
        ExpandPeriodicQueries(search.smallQueries, this->periodic_, this->ll_, this->ur_, expandedSmallQueries);
        ExpandPeriodicQueries(search.bigQueries, this->periodic_, this->ll_, this->ur_, expandedBigQueries);
        search.smallQueries = std::move(expandedSmallQueries);
        search.bigQueries = std::move(expandedBigQueries);
    }
    search.smallResults.clear();
    search.bigResults.clear();
    for(const SmallRangeQueryData<PointT> &query : search.smallQueries)
    {
        search.smallResults[query.pointIdx] = 0;
    }
    for(const BigRangeQueryData<PointT> &query : search.bigQueries)
    {
        search.bigResults[query.pointIdx] = 0;
    }

    // the searches that reach other ranks' domains (the others need no message)
    search.otherRankSmall.clear();
    search.otherRankBig.clear();
    #ifdef MADVORO_WITH_MPI
        if(search.envAgent != nullptr)
        {
            const auto reachesOtherRanks = [&search](const auto &query)
            {
                for(int otherRank : search.envAgent->getIntersectingRanks(PointT(query.center.x, query.center.y, query.center.z), query.radius))
                {
                    if(otherRank != search.rank)
                        return true;
                }
                return false;
            };
            for(size_t j = 0; j < search.smallQueries.size(); ++j)
            {
                if(reachesOtherRanks(search.smallQueries[j]))
                    search.otherRankSmall.push_back(j);
            }
            for(size_t j = 0; j < search.bigQueries.size(); ++j)
            {
                if(reachesOtherRanks(search.bigQueries[j]))
                    search.otherRankBig.push_back(j);
            }
        }
    #endif // MADVORO_WITH_MPI
    return not (search.smallQueries.empty() and search.bigQueries.empty());
}

/**
 * \brief The second part of a round of a thread subdomain's ghost search, after the
 * points other ranks sent were added to `otherRankPoints`: the searches in the points
 * of the other subdomains and of other ranks, the mirrors, and the points of the next
 * round (as in a round of BringGhostPointsToBuild).
*/
template <typename PointT>
void Voronoi3D<PointT>::FinishSubdomainRound(const RankGhostPoints<PointT> &otherRankPoints)
{
    SubdomainGhostSearch &search = *this->subdomainSearch_;
    // the points other ranks sent follow the rank's points
    const std::vector<PointT> &sent = otherRankPoints.Points();
    for(size_t i = this->allMyPoints.size() - otherRankPoints.FirstIndex(); i < sent.size(); ++i)
    {
        this->allMyPoints.push_back(sent[i]);
    }
    if(search.smallQueries.empty() and search.bigQueries.empty())
    {
        return;
    }

    // The points other ranks sent for this subdomain's searches, added as BringRemoteGhostPoints
    // adds them: those of the big searches, then those of the small ones, each in the order
    // they arrived (their order among the rank's points). So one subdomain adds the points in
    // the order of a build as one domain, which decides the Delaunay of degenerate points.
    std::array<std::vector<size_t>, 2> received; // (big, small)
    for(const typename SubdomainGhostSearch::OtherRankAnswer &answer : search.otherRankAnswers)
    {
        std::vector<size_t> &into = received[answer.big ? 0 : 1];
        into.insert(into.end(), answer.points.begin(), answer.points.end());
        if(answer.big)
            search.bigResults[search.bigQueries[answer.query].pointIdx] += answer.points.size();
        else
            search.smallResults[search.smallQueries[answer.query].pointIdx] += answer.points.size();
    }
    search.otherRankAnswers.clear();
    for(std::vector<size_t> &indices : received)
    {
        std::sort(indices.begin(), indices.end());
        std::vector<PointT> answered;
        for(const size_t &pointIdxInAll : indices)
        {
            if(search.ignorePoints[ZERO_IMAGE_CODE].insert(pointIdxInAll).second)
            {
                this->indicesInAllMyPoints[this->del_.points_.size() + answered.size()] = pointIdxInAll;
                answered.push_back(this->allMyPoints[pointIdxInAll]);
            }
        }
        this->BuildExtraTracked(answered);
    }

    // then the points of the other subdomains, and the points other ranks sent for other subdomains
    // (searches of the periodic images of the box: the images of the rank's points, the
    // subdomain's own included; an image of a point of another rank comes from that rank)
    std::vector<SmallRangeQueryData<PointT>> smallQueries, smallImageQueries;
    std::vector<BigRangeQueryData<PointT>> bigQueries, bigImageQueries;
    for(const SmallRangeQueryData<PointT> &query : search.smallQueries)
    {
        (ImageCode(query.imageTranslation) == ZERO_IMAGE_CODE ? smallQueries : smallImageQueries).push_back(query);
    }
    for(const BigRangeQueryData<PointT> &query : search.bigQueries)
    {
        (ImageCode(query.imageTranslation) == ZERO_IMAGE_CODE ? bigQueries : bigImageQueries).push_back(query);
    }
    const bool selfQueriesCanFindPoints = (search.ignorePoints[ZERO_IMAGE_CODE].size() < this->allMyPoints.size());
    if(selfQueriesCanFindPoints)
    {
        this->BringSelfGhostPoints(bigQueries, smallQueries, search.bigAgent, search.smallAgent, search.bigResults,
                                   search.smallResults, search.ignorePoints);
    }
    else
    {
        this->RecordEmptySelfAnswers(bigQueries, smallQueries, search.bigAgent, search.smallAgent, search.bigResults,
                                     search.smallResults, search.ignorePoints);
    }
    if(not (smallImageQueries.empty() and bigImageQueries.empty()))
    {
        this->BringSelfGhostPoints(bigImageQueries, smallImageQueries, search.imageBigAgent, search.imageSmallAgent, search.bigResults,
                                   search.smallResults, search.ignorePoints);
    }

    std::vector<PointT> newPoints;
    newPoints.reserve(search.mirroredPoints.size());
    for(const std::pair<size_t, size_t> &pairFacePoint : search.mirroredPoints)
    {
        if(search.mirrored.insert(pairFacePoint).second)
        {
            newPoints.push_back(MirrorPoint(search.box[pairFacePoint.first], this->del_.points_[pairFacePoint.second]));
        }
    }
    this->BuildExtraTracked(newPoints);

    this->R_.resize(this->del_.tetras_.size(), RADIUS_UNINITIALIZED);
    ContainerOps::conditional_shrink(this->R_);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();

    std::tie(search.smallPoints, search.largePoints) = this->DetermineNextIterationPoints(search.iterations, search.firstLargeIteration, search.currentRadiuses,
                                                                                          search.smallResults, search.bigResults);
}

/**
 * \brief The end of a thread subdomain's build, after its ghost search: its tessellation.
*/
template <typename PointT>
void Voronoi3D<PointT>::EndSubdomain(void)
{
    this->FinishPartialBuild(this->subdomainSearch_->order);
}

/**
 * \brief Builds the tessellation of the points (the built points of allMyPoints, as
 * indicesInAllMyPoints lists them) from thread subdomains.
 * The built points are cut into contiguous ranges of their Hilbert order. Each range is
 * a subdomain, built by its own Voronoi3D as a partial build of the rank's points. In a
 * partial build the rank's points that are not built are ghosts of any subdomain, as
 * the points of other subdomains are; with periodic boundaries each subdomain also
 * searches the periodic images of the box, in the rank's points (its own included),
 * and other ranks send the images of their points. The
 * subdomains search for their ghosts together, round by round, as one domain does:
 * in each round each subdomain prepares its searches; with `otherRanks`, the rank
 * sends the searches that reach other ranks in one exchange, and adds the points it
 * receives to the points the subdomains search; then each subdomain searches the
 * rank's points and the received points, and adds what it finds. The rounds end when
 * no subdomain, on any rank, searches any more. The subdomains' tessellations are then
 * merged (see MergeSubdomains), and the ghosts the rank received, and the ghosts that
 * are copies of its points, are recorded as in a build as one domain. Expects the build
 * to be prepared up to and including BuildInitialize.
 * `knownGhosts` are points of other ranks the rank already has, which the subdomains
 * search from the first round, after the rank's points and the four bounding points
 * (MockMesh knows every ghost the rank needs, and searches no other rank).
 * The subdomains' work runs in parallel on the host's threads (a VOLT::HostParallelFor of
 * "madvoro.build.subdomains"), and touches only the subdomain's own Voronoi3D and what the rank
 * shares with it read-only; only the rank's own thread talks to other ranks, between
 * the parallel parts. A loop started inside a parallel loop runs serially on its
 * thread (VOLT), so a subdomain built in parallel runs its own geometry serially on
 * its thread, whatever the geometry's feature is configured to: the subdomains are
 * built the same way on one host thread, on many, and next to a device.
 * Octree nodes come from one pool without a lock, so the subdomains neither build nor
 * destroy trees: the rank builds them and releases the last build's here.
*/
template <typename PointT>
void Voronoi3D<PointT>::BuildFromThreadSubdomains([[maybe_unused]] bool otherRanks, const std::vector<PointT> *knownGhosts)
{
    const size_t pointsNum = this->Norg_; // the points built
    const size_t rankPointsNum = this->allMyPoints.size(); // the rank's points (a partial build does not build all)
    const size_t count = std::min({this->threadSubdomainCount_, pointsNum, SubdomainGrid<PointT>::MAX_SUBDOMAINS});
    const auto searchStart = std::chrono::high_resolution_clock::now();
    // Wall time of each phase of the build, printed on rank 0 at the end
    std::vector<std::pair<const char *, double>> phaseTimes;
    auto phaseStart = searchStart;
    const auto endPhase = [&phaseTimes, &phaseStart](const char *name)
    {
        const auto now = std::chrono::high_resolution_clock::now();
        phaseTimes.emplace_back(name, std::chrono::duration<double>(now - phaseStart).count());
        phaseStart = now;
    };

    // The last build's trees, released on the host threads (the shared objects stay, empty,
    // until the trees below replace them)
    const auto &treeParallelFor = voronoi_detail::PointsParallelFor;
    if(this->myPointsTree != nullptr and this->myPointsTree != this->allMyPointsTree)
    {
        this->myPointsTree->clearParallel(treeParallelFor);
    }
    if(this->allMyPointsTree != nullptr)
    {
        this->allMyPointsTree->clearParallel(treeParallelFor);
    }
    endPhase("release last trees");

    // The built points, in the order of the build
    std::vector<size_t> builtIndex(pointsNum);
    bool builtInOrder = (pointsNum == rankPointsNum);
    for(size_t k = 0; k < pointsNum; ++k)
    {
        // the built points are the map's first keys, 0 to pointsNum - 1
        const auto entry = this->indicesInAllMyPoints.nth(k);
        builtIndex[k] = (entry->first == k) ? entry->second : this->indicesInAllMyPoints.at(k);
        builtInOrder = builtInOrder and (builtIndex[k] == k);
    }
    const std::vector<PointT> builtPoints = builtInOrder ? std::vector<PointT>() : MadVoro::ContainerOps::VectorValues(this->allMyPoints, builtIndex);

    // Subdomain s is the range [s * pointsNum / count, (s + 1) * pointsNum / count) of the
    // Hilbert order of the built points
    // (on as many threads as subdomains)
    const std::vector<size_t> order = HilbertOrder3D(this->allMyPoints, treeParallelFor, static_cast<unsigned>(count));
    const std::vector<size_t> builtOrder = builtInOrder ? order : HilbertOrder3D(builtPoints, treeParallelFor, static_cast<unsigned>(count));
    endPhase("hilbert order");

    // One tree of the rank's points, and one of the built points (the same tree when the
    // rank builds all its points in their order), each inserted along its Hilbert order
    const PointT width = this->ur_ - this->ll_;
    const auto pointIn = [](const std::vector<PointT> &treePoints) { return [&treePoints](size_t i) -> const PointT & { return treePoints[i]; }; };
    this->allMyPointsTree = this->BuildPointsTree(order, pointIn(this->allMyPoints));
    this->myPointsTree = builtInOrder ? this->allMyPointsTree : this->BuildPointsTree(builtOrder, pointIn(builtPoints));
    endPhase("trees");
    const auto subdomainBegin = [pointsNum, count](size_t s) { return s * pointsNum / count; };

    // What the subdomains search: the rank's points, where there may be points of other
    // subdomains (or points not built, which no subdomain has), and the points other ranks
    // send (indices from rankPointsNum on)
    using subdomain_t = typename SubdomainGrid<PointT>::subdomain_t;
    std::vector<subdomain_t> subdomainOf(rankPointsNum, static_cast<subdomain_t>(count));
    for(size_t s = 0; s < count; ++s)
    {
        for(size_t i = subdomainBegin(s); i < subdomainBegin(s + 1); ++i)
        {
            subdomainOf[builtIndex[builtOrder[i]]] = static_cast<subdomain_t>(s);
        }
    }
    const std::shared_ptr<SubdomainGrid<PointT>> grid = std::make_shared<SubdomainGrid<PointT>>(this->allMyPoints, subdomainOf);
    // (with periodic boundaries other ranks send periodic images too, up to a period outside the box)
    const PointT period = this->HasPeriodicBoundaries() ? width : PointT();
    const std::shared_ptr<RankGhostPoints<PointT>> otherRankPoints = std::make_shared<RankGhostPoints<PointT>>(this->ll_ - period, this->ur_ + period, rankPointsNum);
    const std::shared_ptr<OctTreeFinder<PointT>> pointsFinder = std::make_shared<OctTreeFinder<PointT>>(this->allMyPointsTree.get(), this->allMyPoints);
    // other ranks' searches are answered from the rank's own points
    this->rangeFinder = pointsFinder;

    std::vector<std::unique_ptr<Voronoi3D<PointT>>> &subdomains = this->threadSubdomains_.meshes;
    subdomains.resize(count);
    // Made on this thread (a tessellation's construction may call MPI)
    for(size_t s = 0; s < count; ++s)
    {
        if(subdomains[s] == nullptr)
        {
            subdomains[s] = std::make_unique<Voronoi3D<PointT>>(this->ll_, this->ur_);
            #ifdef MADVORO_WITH_MPI
                // a subdomain talks to no other rank
                subdomains[s]->SetPointsManager(nullptr);
            #endif // MADVORO_WITH_MPI
        }
    }
    // In parallel: each subdomain releases its last build's trees
    VOLT::HostParallelFor("madvoro.build.subdomains", count, [&](size_t s)
    {
        Voronoi3D<PointT> &subdomain = *subdomains[s];
        subdomain.ll_ = this->ll_;
        subdomain.ur_ = this->ur_;
        subdomain.box_faces_ = this->box_faces_;
        subdomain.periodic_ = this->periodic_;
        // Release the trees of the last build here, not on the subdomain threads
        subdomain.allMyPointsTree = this->allMyPointsTree;
        subdomain.myPointsTree.reset();
        subdomain.rangeFinder.reset(); // (the last build's finder owns that build's tree of points other ranks sent)
        subdomain.sharedPointsTree_ = this->allMyPointsTree;
        subdomain.sharedRangeFinder_ = std::make_shared<SubdomainRangeFinder<PointT>>(pointsFinder, otherRankPoints, grid, static_cast<subdomain_t>(s));
    });
    // The searches are made on this thread: their range agents ask MPI for the rank and the size
    for(size_t s = 0; s < count; ++s)
    {
        subdomains[s]->subdomainSearch_ = std::make_shared<SubdomainGhostSearch>(subdomains[s]->sharedRangeFinder_.get(), pointsFinder.get());
    }

    // An exception of a subdomain is rethrown after all of them ran (the lowest subdomain's)
    const auto forEachSubdomain = [&](const auto &task)
    {
        VOLT::HostParallelFor("madvoro.build.subdomains", count, task);
    };

    // The mesh's points while searching: the built points, the bounding points (set by the
    // merge), then the points other ranks send
    this->del_.points_ = builtInOrder ? this->allMyPoints : builtPoints;
    this->del_.points_.resize(pointsNum + 4);
    const auto addOtherRankPoints = [&](const std::vector<PointT> &received)
    {
        this->del_.points_.insert(this->del_.points_.end(), received.begin(), received.end());
        otherRankPoints->AddAll(received, voronoi_detail::GhostsParallelFor);
        grid->AddOtherRankPoints(received.begin(), received.end());
    };

    std::vector<std::vector<size_t>> subdomainIndices(count);
    VOLT::HostParallelFor("madvoro.build.subdomains", count, [&](size_t s)
    {
        // in the order of the build, so one subdomain is the same build as one domain
        std::vector<size_t> built(builtOrder.begin() + subdomainBegin(s), builtOrder.begin() + subdomainBegin(s + 1));
        std::sort(built.begin(), built.end());
        for(const size_t &k : built)
        {
            subdomainIndices[s].push_back(builtIndex[k]);
        }
    });
    endPhase("subdomain setup");
    forEachSubdomain([&](size_t s)
    {
        // A subdomain reads and writes the radii of its own points only (by their index
        // among the rank's points): copy those, not the whole array
        std::vector<double> &radii = subdomains[s]->radiuses;
        radii.resize(this->radiuses.size());
        for(const size_t &pointIdx : subdomainIndices[s])
        {
            radii[pointIdx] = this->radiuses[pointIdx];
        }
        subdomains[s]->BeginSubdomain(this->allMyPoints, subdomainIndices[s]);
    });
    endPhase("subdomain Delaunay");
    if(knownGhosts != nullptr)
    {
        addOtherRankPoints(*knownGhosts);
    }

    // The setup's wall time exchanging last build's ghosts with other ranks, and adding them
    double exchangingLastGhosts = 0, addingLastGhosts = 0;
    #ifdef MADVORO_WITH_MPI
        // As BringGhostPointsToBuild does with other ranks
        int size = 1;
        std::vector<int> alreadyRecvProcs;
        std::optional<SentPointsContainer> pointsContainer;
        std::optional<BigRangeAgent<PointT>> bigRangeAgent;
        std::optional<SmallRangeAgent<PointT>> smallRangeAgent;
        if(otherRanks)
        {
            const MPI_Comm comm = MPI_COMM_WORLD;
            MPI_Comm_size(comm, &size);
            auto setupStart = std::chrono::high_resolution_clock::now();
            auto [ghostPointsFromLastBuild, alreadySentPoints1, alreadyRecvPoints1] = this->InitialGhostPointsExchange(comm);
            exchangingLastGhosts = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - setupStart).count();
            setupStart = std::chrono::high_resolution_clock::now();
            std::vector<int> alreadySentProcs;
            std::vector<std::vector<size_t>> alreadySentPoints2, alreadyRecvPoints2;
            for(rank_t _rank = 0; _rank < size; _rank++)
            {
                if(alreadySentPoints1[_rank].size() > 0)
                {
                    alreadySentProcs.push_back(_rank);
                    alreadySentPoints2.emplace_back(std::move(alreadySentPoints1[_rank]));
                }
                if(alreadyRecvPoints1[_rank].size() > 0)
                {
                    alreadyRecvProcs.push_back(_rank);
                    alreadyRecvPoints2.emplace_back(std::move(alreadyRecvPoints1[_rank]));
                }
            }
            this->SetGhostArray(alreadyRecvProcs, alreadyRecvPoints2);
            addOtherRankPoints(ghostPointsFromLastBuild);
            pointsContainer.emplace(alreadySentProcs, alreadySentPoints2);
            addingLastGhosts = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - setupStart).count();

            const std::shared_ptr<EnvironmentAgent<PointT>> envAgent = this->pointsManager->getEnvironmentAgent();
            if(!envAgent)
            {
                throw MadVoro::Exception::MadVoroException("BuildFromThreadSubdomains: environment agent is null");
            }
            bigRangeAgent.emplace(pointsFinder.get(), envAgent, *pointsContainer, comm);
            smallRangeAgent.emplace(pointsFinder.get(), envAgent, *pointsContainer, comm);
            voronoi_detail::AnswerSearchesOnThreads(comm, *bigRangeAgent, *smallRangeAgent);
            int rank;
            MPI_Comm_rank(comm, &rank);
            for(const std::unique_ptr<Voronoi3D<PointT>> &subdomain : subdomains)
            {
                subdomain->subdomainSearch_->envAgent = envAgent;
                subdomain->subdomainSearch_->rank = rank;
            }
        }
    #else // MADVORO_WITH_MPI
        const int size = 1;
    #endif // MADVORO_WITH_MPI

    // The ghost rounds' wall time by part: the subdomains' preparing and searching (on the threads), the rank
    // thread's exchange with other ranks, and the wait for the end-of-round reduction; and the searches sent
    double preparing = 0, exchanging = 0, searchingTime = 0, waiting = 0;
    // and within the exchange: the query batches (of which answering other ranks, and communicating)
    double batches = 0, answering = 0, communicating = 0;
    size_t searchesSent = 0;
    auto partStart = std::chrono::high_resolution_clock::now();
    // the ghost rounds' setup on the rank thread: last build's ghosts and the search agents
    const double settingUp = std::chrono::duration<double>(partStart - phaseStart).count();
    const auto endPart = [&partStart](double &total)
    {
        const auto now = std::chrono::high_resolution_clock::now();
        total += std::chrono::duration<double>(now - partStart).count();
        partStart = now;
    };
    size_t rounds = 0;
    std::vector<char> searching(count, 0);
    while(true)
    {
        rounds++;
        partStart = std::chrono::high_resolution_clock::now();
        forEachSubdomain([&](size_t s) { searching[s] = subdomains[s]->PrepareSubdomainRound() ? 1 : 0; });
        endPart(preparing);
        int finished = std::none_of(searching.begin(), searching.end(), [](char c) { return c != 0; }) ? 1 : 0;
        #ifdef MADVORO_WITH_MPI
            MPI_Request finishedReq;
            int I_finished = finished;
            if(otherRanks)
            {
                MPI_Iallreduce(&I_finished, &finished, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, &finishedReq);
                // The searches of every subdomain that reach other ranks, in one exchange. A
                // search is sent with its point's index among the rank's points (unique among
                // the subdomains), and the points sent for it go to the subdomain that asked.
                std::vector<BigRangeQueryData<PointT>> bigQueries;
                std::vector<SmallRangeQueryData<PointT>> smallQueries;
                std::vector<std::pair<size_t, size_t>> bigOrigins, smallOrigins; // (subdomain, search)
                for(size_t s = 0; s < count; ++s)
                {
                    const Voronoi3D<PointT> &subdomain = *subdomains[s];
                    const SubdomainGhostSearch &search = *subdomain.subdomainSearch_;
                    for(const size_t &j : search.otherRankBig)
                    {
                        bigQueries.push_back(search.bigQueries[j]);
                        bigQueries.back().pointIdx = subdomain.indicesInAllMyPoints.at(search.bigQueries[j].pointIdx);
                        bigOrigins.emplace_back(s, j);
                    }
                    for(const size_t &j : search.otherRankSmall)
                    {
                        smallQueries.push_back(search.smallQueries[j]);
                        smallQueries.back().pointIdx = subdomain.indicesInAllMyPoints.at(search.smallQueries[j].pointIdx);
                        smallOrigins.emplace_back(s, j);
                    }
                }
                searchesSent += bigQueries.size() + smallQueries.size();
                const auto giveAnswers = [&](const auto &batchInfo, const std::vector<std::pair<size_t, size_t>> &origins, bool big)
                {
                    // the batch's points are added after the points other ranks sent so far
                    const size_t first = rankPointsNum + otherRankPoints->Points().size();
                    for(const auto &answer : batchInfo.queriesAnswers)
                    {
                        if(answer.resultIndices.empty())
                            continue;
                        typename SubdomainGhostSearch::OtherRankAnswer given{big, origins[answer.id].second, {}};
                        for(const size_t &index : answer.resultIndices)
                        {
                            given.points.push_back(first + index);
                        }
                        subdomains[origins[answer.id].first]->subdomainSearch_->otherRankAnswers.push_back(std::move(given));
                    }
                };
                const auto runBatch = [&](auto &agent, const auto &queries)
                {
                    const auto batchStart = std::chrono::high_resolution_clock::now();
                    auto batchInfo = agent->runBatch(queries);
                    batches += std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - batchStart).count();
                    answering += batchInfo.answeringSeconds;
                    communicating += batchInfo.communicatingSeconds;
                    return batchInfo;
                };
                QueryBatchInfo<BigRangeQueryData<PointT>, PointT> bigBatchInfo = runBatch(bigRangeAgent, bigQueries);
                this->SetGhostArray(bigRangeAgent->getRecvProc(), bigRangeAgent->getRecvPoints());
                giveAnswers(bigBatchInfo, bigOrigins, true);
                addOtherRankPoints(bigBatchInfo.result);
                QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> smallBatchInfo = runBatch(smallRangeAgent, smallQueries);
                this->SetGhostArray(smallRangeAgent->getRecvProc(), smallRangeAgent->getRecvPoints());
                giveAnswers(smallBatchInfo, smallOrigins, false);
                addOtherRankPoints(smallBatchInfo.result);
            }
        #endif // MADVORO_WITH_MPI
        endPart(exchanging);
        forEachSubdomain([&](size_t s) { subdomains[s]->FinishSubdomainRound(*otherRankPoints); });
        endPart(searchingTime);
        #ifdef MADVORO_WITH_MPI
            if(otherRanks)
            {
                MPI_Wait(&finishedReq, MPI_STATUS_IGNORE);
            }
        #endif // MADVORO_WITH_MPI
        endPart(waiting);
        if(finished == size)
        {
            break;
        }
    }

    endPhase("ghost rounds");
    phaseTimes.emplace_back("(of which: setting up", settingUp);
    phaseTimes.emplace_back("[of which: exchanging last ghosts", exchangingLastGhosts);
    phaseTimes.emplace_back("adding them]", addingLastGhosts);
    phaseTimes.emplace_back("preparing", preparing);
    phaseTimes.emplace_back("exchanging on the rank thread", exchanging);
    phaseTimes.emplace_back("[of which: query batches", batches);
    phaseTimes.emplace_back("{of which: answering other ranks", answering);
    phaseTimes.emplace_back("communicating}]", communicating);
    phaseTimes.emplace_back("searching", searchingTime);
    phaseTimes.emplace_back("waiting at the round's end)", waiting);
    #ifdef MADVORO_WITH_MPI
        if(otherRanks)
        {
            // as at the end of BringGhostPointsToBuild
            const std::vector<std::vector<size_t>> &sentPoints = pointsContainer->getSentData();
            const std::vector<int> &sentProc = pointsContainer->getSentProc();
            this->UpdateDuplicatedPoints(sentProc, sentPoints);
            this->EnsureSymmetry(sentProc, {alreadyRecvProcs, smallRangeAgent->getRecvProc(), bigRangeAgent->getRecvProc()});
        }
    #endif // MADVORO_WITH_MPI
    int rank = 0;
    #ifdef MADVORO_WITH_MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    #endif // MADVORO_WITH_MPI
    if(rank == 0)
    {
        std::cout << "Time for bringing ghosts (" << count << " thread subdomains): "
                  << std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - searchStart).count()
                  << " seconds, " << rounds << " rounds, " << searchesSent << " searches sent to other ranks" << std::endl;
    }

    forEachSubdomain([&](size_t s) { subdomains[s]->EndSubdomain(); });
    endPhase("subdomain Voronoi (EndSubdomain)");

    std::vector<const Voronoi3D<PointT> *> parts;
    for(const std::unique_ptr<Voronoi3D<PointT>> &subdomain : subdomains)
    {
        parts.push_back(subdomain.get());
    }
    // The merge reuses the last merge's arrays, which BuildInitialize kept with their
    // elements, so a rebuild neither frees nor constructs them again
    SubdomainMerge<PointT> storage = std::move(this->threadSubdomains_.storage);
    // Where each point a subdomain may have goes: the built points by their order in the
    // build, then the points other ranks sent after the bounding points
    constexpr size_t NOT_BUILT = std::numeric_limits<size_t>::max();
    const size_t otherRankPointsNum = otherRankPoints->Points().size();
    std::vector<size_t> mergedIndexOf(rankPointsNum + otherRankPointsNum, NOT_BUILT);
    for(size_t k = 0; k < pointsNum; ++k)
    {
        mergedIndexOf[builtIndex[k]] = k;
    }
    for(size_t i = 0; i < otherRankPointsNum; ++i)
    {
        mergedIndexOf[rankPointsNum + i] = pointsNum + 4 + i;
    }
    SubdomainMerge<PointT> merged = MergeSubdomains(parts, this->del_.points_, pointsNum, mergedIndexOf, rankPointsNum, std::move(storage));
    endPhase("merge");
    this->del_.points_ = std::move(merged.points);
    this->del_.Norg_ = pointsNum;
    this->FacesInCell_ = std::move(merged.cellFaces);
    this->FaceNeighbors_ = std::move(merged.faceNeighbors);
    this->PointsInFace_ = std::move(merged.faceVertices);
    this->area_ = std::move(merged.faceArea);
    this->Face_CM_ = std::move(merged.faceCM);
    this->tetra_centers_ = std::move(merged.vertices);
    this->volume_ = std::move(merged.volume);
    this->CM_ = std::move(merged.CM);
    // the ghosts that are copies of the rank's points are the rank's points (as a build as
    // one domain records them), after the points other ranks sent
    for(size_t g = 0; g < merged.rankPointGhosts.size(); ++g)
    {
        this->indicesInAllMyPoints[pointsNum + 4 + otherRankPointsNum + g] = merged.rankPointGhosts[g];
    }
    // a periodic image lies outside the box, by the translation from its point
    this->periodicImageTranslation_.assign(this->del_.points_.size(), PointT());
    if(this->HasPeriodicBoundaries())
    {
        for(size_t i = pointsNum + 4; i < this->del_.points_.size(); ++i)
        {
            this->periodicImageTranslation_[i] = this->InferPeriodicTranslation(this->del_.points_[i]);
        }
    }

    // the radii carried to the next build: each point's, from the subdomain that built it
    forEachSubdomain([&](size_t s)
    {
        const Voronoi3D<PointT> &subdomain = *subdomains[s];
        for(size_t j = 0; j < subdomain.Norg_; ++j)
        {
            const size_t pointIdx = subdomain.indicesInAllMyPoints.at(j);
            this->radiuses[pointIdx] = subdomain.radiuses[pointIdx];
        }
    });
    this->SyncPartialBuildData(this->CM_, this->all_CM);
    this->ShiftPeriodicImageCMs();
    endPhase("after merge");
    if(rank == 0)
    {
        std::cout << "Thread subdomain build phases:";
        for(const auto &[name, seconds] : phaseTimes)
        {
            std::cout << " " << name << " " << seconds << " s;";
        }
        std::cout << std::endl;
    }
}

template <typename PointT>
void Voronoi3D<PointT>::BuildVoronoi(std::vector<size_t> const &order)
{
    #ifdef MADVORO_GEOMETRY_TIMING
        auto timePoint = std::chrono::high_resolution_clock::now();
        const auto reportTime = [&timePoint](const char *caption)
        {
            const auto now = std::chrono::high_resolution_clock::now();
            int timingRank = 0;
            #ifdef MADVORO_WITH_MPI
                MPI_Comm_rank(MPI_COMM_WORLD, &timingRank);
            #endif // MADVORO_WITH_MPI
            if(timingRank == 0)
                std::cout << "Time for " << caption << ": " << std::chrono::duration<double>(now - timePoint).count() << " seconds" << std::endl;
            timePoint = now;
        };
    #else // MADVORO_GEOMETRY_TIMING
        const auto reportTime = [](const char *) {};
    #endif // MADVORO_GEOMETRY_TIMING

    // Flat copies of the Delaunay and of each point's tetrahedra. The tetrahedra are
    // kept in PointTetras_'s order, which decides the face numbering.
    flatMesh_ = Geometry::MakeFlatMesh(del_, PointTetras_);
    const std::size_t Ntetra = del_.tetras_.size();
    flatVoronoi_ = Geometry::FlatVoronoi();
    flatVoronoi_.ResizeCellsAndTetras(Norg_, Ntetra);
    reportTime("flat mesh");

    // Circumcenters. GetRadius caches a tetrahedron's radius in R_ and its center in
    // tetra_centers_, and SetPointTetras resets R_ for every tetrahedron the Delaunay
    // changed, so a positive R_ marks a center that is still valid. Reuse is only
    // trusted when no Delaunay change is pending.
    const bool reuseCenters = del_.newTetras_.empty() and del_.changed_tetras_.empty() and R_.size() >= Ntetra;
    VOLT::vector<std::uint8_t> computeCenter(Ntetra, 0);
    {
        VOLT::vector<std::uint8_t> &compute = computeCenter;
        VOLT::vector<Geometry::FlatPoint> &vertices = flatVoronoi_.vertices;
        VOLT::HostParallelFor("madvoro.build.cells", Ntetra, [&](std::size_t i)
        {
            if(not ShouldCalcTetraRadius(del_.tetras_[i], Norg_))
                return;
            if(reuseCenters and R_[i] > 0)
                vertices[i] = Geometry::ToFlatPoint(tetra_centers_[i]);
            else
                compute[i] = 1;
        });
    }
    Geometry::ComputeCircumcenters(flatMesh_, computeCenter, flatVoronoi_);
    {
        const VOLT::vector<std::uint8_t> &compute = computeCenter;
        VOLT::vector<Geometry::FlatPoint> &vertices = flatVoronoi_.vertices;
        VOLT::vector<Geometry::GeometryStatus> &status = flatVoronoi_.tetraStatus;
        VOLT::HostParallelFor("madvoro.build.cells", Ntetra, [&](std::size_t i)
        {
            if(compute[i] != 0)
            {
                if(status[i] == Geometry::GeometryStatus::Ok)
                    tetra_centers_[i] = PointT(vertices[i].x, vertices[i].y, vertices[i].z);
                return;
            }
            #ifndef NDEBUG
                if(ShouldCalcTetraRadius(del_.tetras_[i], Norg_))
                {
                    const Geometry::FlatMeshView mesh = flatMesh_.View();
                    Geometry::FlatPoint check{0.0, 0.0, 0.0};
                    double radius = 0;
                    const Tetrahedron &tetra = del_.tetras_[i];
                    if(Geometry::Circumcenter(mesh.points[tetra.points[0]], mesh.points[tetra.points[1]], mesh.points[tetra.points[2]],
                                              mesh.points[tetra.points[3]], check, radius) == Geometry::GeometryStatus::Ok)
                        assert(check.x == vertices[i].x and check.y == vertices[i].y and check.z == vertices[i].z);
                }
            #endif // NDEBUG
        });
        for(std::size_t i = 0; i < Ntetra; ++i)
        {
            if(status[i] == Geometry::GeometryStatus::NeedsHost)
            {
                CalcTetraRadiusCenterHiPrecision(i);
                vertices[i] = Geometry::ToFlatPoint(tetra_centers_[i]);
                status[i] = Geometry::GeometryStatus::Ok;
            }
        }
    }
    reportTime("circumcenters");

    // Faces. Faces against points outside the domain (that are not periodic images) use a looser small-area cut.
    VOLT::vector<std::uint8_t> looseAreaCut(del_.points_.size());
    {
        VOLT::vector<std::uint8_t> &loose = looseAreaCut;
        VOLT::HostParallelFor("madvoro.build.cells", loose.size(), [&](std::size_t p)
        {
            loose[p] = (IsPointOutsideBox(p) and not IsPeriodicImage(p)) ? 1 : 0;
        });
    }
    const VOLT::vector<Geometry::flat_index_t> buildOrder(order);
    const Geometry::FaceBuildReport report = Geometry::ComputeFaces(flatMesh_, buildOrder, looseAreaCut, flatVoronoi_);
    if(report.result.error != Geometry::FaceBuildError::None)
    {
        const size_t point = report.point;
        const size_t point_other = report.result.other;
        std::string message = "Voronoi3D:BuildVoronoi: face construction failed";
        switch(report.result.error)
        {
            case Geometry::FaceBuildError::BadNextLoopTetra:
                message = "Bad NextLoopTetra";
                break;
            case Geometry::FaceBuildError::FanTooLong:
                message = "Voronoi3D:BuildVoronoi: the tetrahedron fan around a face visited more tetrahedra than the point has";
                break;
            case Geometry::FaceBuildError::BigTetraNeighbor:
                message = "Neighboring big tet point";
                break;
            case Geometry::FaceBuildError::DegenerateFace:
                message = "MakeRightHandFace: every edge of the face is degenerate";
                break;
            case Geometry::FaceBuildError::NoSecondEdge:
                message = "MakeRightHandFace: could not find a second non degenerate edge of the face";
                break;
            default:
                break;
        }
        MadVoro::Exception::MadVoroException eo(message);
        if(report.result.error == Geometry::FaceBuildError::FanTooLong)
        {
            eo.addEntry("fan size", report.result.fanSize);
            eo.addEntry("tetras of point", PointTetras_[point].size());
        }
        if(report.result.error == Geometry::FaceBuildError::BigTetraNeighbor)
        {
            eo.addEntry("Bounding Box", std::make_pair(this->ll_, this->ur_));
        }
        eo.addEntry("point", point);
        eo.addEntry("point_other", point_other);
        eo.addEntry("Norg", Norg_);
        eo.addEntry("Point", del_.points_[point]);
        if(point_other < del_.points_.size())
            eo.addEntry("Point other", del_.points_[point_other]);
        throw eo;
    }
    reportTime("faces");

    // The tessellation in the containers the rest of Voronoi3D reads
    const Geometry::ConstFlatVoronoiView faces = std::as_const(flatVoronoi_).View();
    const std::size_t Nfaces = faces.faceCount;
    FacesInCell_.resize(Norg_);
    PointsInFace_.resize(Nfaces);
    FaceNeighbors_.resize(Nfaces);
    area_.resize(Nfaces);
    Face_CM_.resize(Nfaces);
    VOLT::HostParallelFor("madvoro.build.cells", Norg_, [&](std::size_t c)
    {
        FacesInCell_[c].assign(faces.cellFaces + faces.cellFaceOffsets[c], faces.cellFaces + faces.cellFaceOffsets[c + 1]);
    });
    VOLT::HostParallelFor("madvoro.build.cells", Nfaces, [&](std::size_t f)
    {
        PointsInFace_[f].assign(faces.faceVertices + faces.faceVertexOffsets[f], faces.faceVertices + faces.faceVertexOffsets[f + 1]);
        FaceNeighbors_[f] = std::make_pair(faces.faceNeighbor0[f], faces.faceNeighbor1[f]);
        area_[f] = faces.faceArea[f];
        Face_CM_[f] = PointT(faces.faceCM[f].x, faces.faceCM[f].y, faces.faceCM[f].z);
    });
    reportTime("copying faces");
}

template <typename PointT>
inline double Voronoi3D<PointT>::GetRadius(const size_t &index) const
{ 
    if(R_[index] < 0)
    {
        // Compute and cache the circumcenter; tetrahedra the kernel cannot certify are
        // recomputed in extended precision.
        const Tetrahedron &tetra = del_.tetras_[index];
        Geometry::FlatPoint center{0.0, 0.0, 0.0};
        double radius = 0;
        const Geometry::GeometryStatus status = Geometry::Circumcenter(
            Geometry::ToFlatPoint(del_.points_[tetra.points[0]]), Geometry::ToFlatPoint(del_.points_[tetra.points[1]]),
            Geometry::ToFlatPoint(del_.points_[tetra.points[2]]), Geometry::ToFlatPoint(del_.points_[tetra.points[3]]),
            center, radius);
        tetra_centers_[index] = PointT(center.x, center.y, center.z);
        R_[index] = (status == Geometry::GeometryStatus::Ok) ? radius : CalcTetraRadiusCenterHiPrecision(index);
    }
    if(std::isnan(this->R_[index]) or not std::isfinite(this->R_[index]))
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D:GetRadius: Radius is invalid");
        size_t N_points = this->del_.points_.size();
		bool found = false;
        for(size_t i = 0; i < N_points; ++i)
		{
			for(size_t j = 0; j < N_points; ++j)
			{
				if(i != j and this->del_.points_[i] == this->del_.points_[j])
				{
					eo.Append2ErrorMessage(" - Duplicated point found");
					eo.addEntry("Point1", this->del_.points_[i]);
					eo.addEntry("Point2", this->del_.points_[j]);
                    eo.addEntry("Point Index 1", i);
                    eo.addEntry("Point Index 2", j);
                    found = true;
                    break;
				}
			}
            if(found)
            {
                break;
            }
		}
		eo.Append2ErrorMessage(" - Though no duplicated points found");
        eo.addEntry("Radius", this->R_[index]);
        eo.addEntry("Tetra Index", index);
        const Tetrahedron &tet = this->del_.tetras_[index];
        eo.addEntry("Tetra Points Indices", std::vector({tet.points[0], tet.points[1], tet.points[2], tet.points[3]}));
        eo.addEntry("Tetra Points", std::vector({this->del_.points_[tet.points[0]], this->del_.points_[tet.points[1]], this->del_.points_[tet.points[2]], this->del_.points_[tet.points[3]]}));
        eo.addEntry("Norg", this->Norg_);
        throw eo;
    }
    return this->R_[index];
}

template <typename PointT>
void Voronoi3D<PointT>::FindIntersectionsSingle(vector<Face3D<PointT>> const &box, std::size_t point, Sphere<PointT> &sphere,
                                                                                vector<size_t> &intersecting_faces, std::vector<double> &Rtemp, std::vector<PointT> &vtemp)
{
    intersecting_faces.clear();
    std::size_t N = PointTetras_[point].size();
    Rtemp.resize(N);
    vtemp.resize(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        Rtemp[i] = GetRadius(PointTetras_[point][i]);
        vtemp[i] = tetra_centers_[PointTetras_[point][i]];
    }
    size_t bsize = box.size();
    for (std::size_t j = 0; j < bsize; ++j)
    {
        PointT normal = CrossProduct(box[j].vertices[1] - box[j].vertices[0], box[j].vertices[2] - box[j].vertices[0]);
        normal *= (1.0 / fastsqrt(ScalarProd(normal, normal)));
        for (std::size_t i = 0; i < N; ++i)
        {
            sphere.radius = Rtemp[i];
            sphere.center = vtemp[i];
            if (FaceSphereIntersections(box[j], sphere, normal))
            {
                intersecting_faces.push_back(j);
                break;
            }
        }
    }
}

template <typename PointT>
void Voronoi3D<PointT>::GetPointToCheck(std::size_t point, vector<unsigned char> const &checked, vector<std::size_t> &res)
{
    res.clear();
    std::size_t ntetra = PointTetras_[point].size();
    for (std::size_t i = 0; i < ntetra; ++i)
    {
        size_t tetra = PointTetras_[point][i];
        for (std::size_t j = 0; j < 4; ++j)
            if (del_.tetras_[tetra].points[j] < Norg_ && checked[del_.tetras_[tetra].points[j]] == 0)
                res.push_back(del_.tetras_[tetra].points[j]);
    }
    std::sort(res.begin(), res.end());
    MadVoro::ContainerOps::unique_inplace(res);
}

template <typename PointT>
std::size_t Voronoi3D<PointT>::GetFirstPointToCheck(void) const
{
    std::size_t i;
    Tetrahedron const &tet = del_.tetras_[bigtet_];
    for (i = 0; i < 4; ++i)
        if (tet.points[i] < Norg_)
            break;
    if (i < 4)
        return tet.points[i];
    else
        throw MadVoro::Exception::MadVoroException("Can't find first point to start boundary search");
}

template <typename PointT>
vector<std::pair<std::size_t, std::size_t>> Voronoi3D<PointT>::SerialFirstIntersections(void)
{
    vector<Face3D<PointT>> box;
    vector<PointT> normals;
    this->InitialBoxBuild(box, normals);
    size_t Nfaces = box.size();

    //    vector<std::size_t> point_neigh;
    vector<std::pair<std::size_t, std::size_t>> res;
    Sphere<PointT> sphere;
    vector<unsigned char> will_check(Norg_, 0);
    std::size_t cur_loc;
    std::stack<std::size_t> check_stack;
    FirstCheckList(check_stack, will_check, Norg_, del_, PointTetras_);
    std::vector<double> vdist(Nfaces);
    std::vector<PointT> vtemp(Nfaces);
    while (!check_stack.empty())
    {
        cur_loc = check_stack.top();
        check_stack.pop();
        double inv_max = 0;
        size_t max_loc = 0;
        size_t j = 0;
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
        for (; j < Nfaces; ++j)
        {
            vtemp[j] = del_.points_[cur_loc];
            vtemp[j] -= box[j].vertices[0];
            double sprod = vtemp[j].x * normals[j].x + vtemp[j].y * normals[j].y + vtemp[j].z * normals[j].z;
            vdist[j] = 1.0 / std::abs(sprod);
        }
        j = 0;
        for (; j < Nfaces; ++j)
        {
            if (vdist[j] > inv_max)
            {
                inv_max = vdist[j];
                max_loc = j;
            }
        }
        res.push_back(std::pair<std::size_t, std::size_t>(max_loc, cur_loc));
    }
    return res;
}

template <typename PointT>
vector<std::pair<std::size_t, std::size_t>> Voronoi3D<PointT>::SerialFindIntersections(bool first_run)
{
    if (Norg_ < 50)
    {
        vector<std::pair<std::size_t, std::size_t>> res;
        size_t const Nfaces = box_faces_.empty() ? 6 : box_faces_.size();
        res.reserve(Norg_ * Nfaces);
        for (size_t i = 0; i < Norg_; ++i)
            for (size_t j = 0; j < Nfaces; ++j)
                res.push_back(std::pair<std::size_t, std::size_t>(j, i));
        return res;
    }
    std::stack<std::size_t> check_stack;
    vector<Face3D<PointT>> box = box_faces_.empty() ? BuildBox(ll_, ur_) : box_faces_;
    vector<std::size_t> point_neigh;
    vector<std::pair<std::size_t, std::size_t>> res;
    Sphere<PointT> sphere;
    vector<unsigned char> checked(Norg_, 0), will_check(Norg_, 0);
    std::size_t cur_loc;
    if (first_run)
    {
        FirstCheckList(check_stack, will_check, Norg_, del_, PointTetras_);
        //cur_loc = check_stack.top();
        check_stack.pop();
    }
    else
    {
        cur_loc = GetFirstPointToCheck();
        check_stack.push(cur_loc);
        will_check[cur_loc] = true;
    }
    vector<size_t> intersecting_faces;
    std::vector<double> Rtemp;
    std::vector<PointT> vtemp;
    while (!check_stack.empty())
    {
        cur_loc = check_stack.top();
        check_stack.pop();
        checked[cur_loc] = true;
        // Does sphere have any intersections?
        bool added = false;
        FindIntersectionsSingle(box, cur_loc, sphere, intersecting_faces, Rtemp, vtemp);
        if (!intersecting_faces.empty())
        {
            added = true;
            for (std::size_t j = 0; j < intersecting_faces.size(); ++j)
                res.push_back(std::pair<std::size_t, std::size_t>(intersecting_faces[j], cur_loc));
        }
        if (added && !first_run)
        {
            GetPointToCheck(cur_loc, checked, point_neigh);
            std::size_t Nneigh = point_neigh.size();
            for (std::size_t j = 0; j < Nneigh; ++j)
                if (point_neigh[j] < Norg_ && !will_check[point_neigh[j]])
                {
                    check_stack.push(point_neigh[j]);
                    will_check[point_neigh[j]] = true;
                }
        }
    }
    return res;
}

template <typename PointT>
double Voronoi3D<PointT>::CalcTetraRadiusCenterHiPrecision(const size_t &index) const
{
    std::array<boost::multiprecision::cpp_dec_float_50, 3> V0;
    V0[0] = del_.points_[del_.tetras_[index].points[0]].x;
    V0[1] = del_.points_[del_.tetras_[index].points[0]].y;
    V0[2] = del_.points_[del_.tetras_[index].points[0]].z;
    std::array<boost::multiprecision::cpp_dec_float_50, 3> V2;
    V2[0] = del_.points_[del_.tetras_[index].points[1]].x;
    V2[1] = del_.points_[del_.tetras_[index].points[1]].y;
    V2[2] = del_.points_[del_.tetras_[index].points[1]].z;
    std::array<boost::multiprecision::cpp_dec_float_50, 3> V3;
    V3[0] = del_.points_[del_.tetras_[index].points[2]].x;
    V3[1] = del_.points_[del_.tetras_[index].points[2]].y;
    V3[2] = del_.points_[del_.tetras_[index].points[2]].z;
    std::array<boost::multiprecision::cpp_dec_float_50, 3> V4;
    V4[0] = del_.points_[del_.tetras_[index].points[3]].x;
    V4[1] = del_.points_[del_.tetras_[index].points[3]].y;
    V4[2] = del_.points_[del_.tetras_[index].points[3]].z;
    V2[0] -= V0[0];
    V2[1] -= V0[1];
    V2[2] -= V0[2];
    V3[0] -= V0[0];
    V3[1] -= V0[1];
    V3[2] -= V0[2];
    V4[0] -= V0[0];
    V4[1] -= V0[1];
    V4[2] -= V0[2];
    std::array<boost::multiprecision::cpp_dec_float_50, 9> mat;
    mat[0] = V2[0];
    mat[1] = V2[1];
    mat[2] = V2[2];
    mat[3] = V3[0];
    mat[4] = V3[1];
    mat[5] = V3[2];
    mat[6] = V4[0];
    mat[7] = V4[1];
    mat[8] = V4[2];
    boost::multiprecision::cpp_dec_float_50 ba = Calc33Det(mat);
    mat[0] = V2[0] * V2[0] + V2[1] * V2[1] + V2[2] * V2[2];
    mat[1] = V2[1];
    mat[2] = V2[2];
    mat[3] = V3[0] * V3[0] + V3[1] * V3[1] + V3[2] * V3[2];
    mat[4] = V3[1];
    mat[5] = V3[2];
    mat[6] = V4[0] * V4[0] + V4[1] * V4[1] + V4[2] * V4[2];
    mat[7] = V4[1];
    mat[8] = V4[2];
    boost::multiprecision::cpp_dec_float_50 bDx = Calc33Det(mat);
    mat[0] = V2[0] * V2[0] + V2[1] * V2[1] + V2[2] * V2[2];
    mat[1] = V2[0];
    mat[2] = V2[2];
    mat[3] = V3[0] * V3[0] + V3[1] * V3[1] + V3[2] * V3[2];
    mat[4] = V3[0];
    mat[5] = V3[2];
    mat[6] = V4[0] * V4[0] + V4[1] * V4[1] + V4[2] * V4[2];
    mat[7] = V4[0];
    mat[8] = V4[2];
    boost::multiprecision::cpp_dec_float_50 bDy = -Calc33Det(mat);
    mat[0] = V2[0] * V2[0] + V2[1] * V2[1] + V2[2] * V2[2];
    mat[1] = V2[0];
    mat[2] = V2[1];
    mat[3] = V3[0] * V3[0] + V3[1] * V3[1] + V3[2] * V3[2];
    mat[4] = V3[0];
    mat[5] = V3[1];
    mat[6] = V4[0] * V4[0] + V4[1] * V4[1] + V4[2] * V4[2];
    mat[7] = V4[0];
    mat[8] = V4[1];
    boost::multiprecision::cpp_dec_float_50 bDz = Calc33Det(mat);
    boost::multiprecision::cpp_dec_float_50 temp = (bDx / (2 * ba) + V0[0]);
    tetra_centers_[index].x = temp.convert_to<double>();
    temp = (bDy / (2 * ba) + V0[1]);
    tetra_centers_[index].y = temp.convert_to<double>();
    temp = (bDz / (2 * ba) + V0[2]);
    tetra_centers_[index].z = temp.convert_to<double>();
    temp = (boost::multiprecision::sqrt(bDx * bDx + bDy * bDy + bDz * bDz) / ba);
    return 0.5 * temp.convert_to<double>();
}

/*
template <typename PointT>
void Voronoi3D<PointT>::CalcCellCMVolume(std::size_t index)
{
    volume_[index] = 0;
    CM_[index] = PointT();
    std::size_t Nfaces = FacesInCell_[index].size();
    std::array<PointT, 4> tetra;
    tetra[3] = del_.points_[index];
    PointT vtemp;
    for (std::size_t i = 0; i < Nfaces; ++i)
        {
            std::size_t face = FacesInCell_[index][i];
            std::size_t Npoints = PointsInFace_[face].size();
            tetra[0] = tetra_centers_[PointsInFace_[face][0]];
            double fvol = 0;
            for (std::size_t j = 0; j < Npoints - 2; ++j)
	{
	    tetra[1] = tetra_centers_[PointsInFace_[face][j + 1]];
	    tetra[2] = tetra_centers_[PointsInFace_[face][j + 2]];
	    double vol = GetTetraVolume(tetra);
	    fvol += std::abs(vol);
	    GetTetraCM(tetra, vtemp);
	    CM_[index] += std::abs(vol)*vtemp;
	}
            volume_[index] += fvol;
        }
    CM_[index] = CM_[index] / volume_[index];
}
*/


template <typename PointT>
size_t Voronoi3D<PointT>::GetContainingCell(const PointT &point) const
{
    if(!this->HasPeriodicBoundaries())
    {
        return this->myPointsTree->closestPoint(point).getIndex();
    }
    PointT q0 = point;
    this->WrapPeriodicPoint(q0);
    PointT L = this->ur_ - this->ll_;
    size_t bestIdx = this->myPointsTree->closestPoint(q0).getIndex();
    typename PointT::coord_type bestDist2 = abs(this->GetMeshPoint(bestIdx) - q0);
    bestDist2 = bestDist2 * bestDist2;
    std::array<int, 3> shiftRanges[3] = {{0}, {0}, {0}};
    if(this->periodic_[0])
    {
        shiftRanges[0] = {-1, 0, 1};
    }
    if(this->periodic_[1])
    {
        shiftRanges[1] = {-1, 0, 1};
    }
    if(this->periodic_[2])
    {
        shiftRanges[2] = {-1, 0, 1};
    }
    for(int sx : shiftRanges[0])
    {
        for(int sy : shiftRanges[1])
        {
            for(int sz : shiftRanges[2])
            {
                if(sx == 0 && sy == 0 && sz == 0)
                {
                    continue;
                }
                PointT qi(q0.x + L.x * sx, q0.y + L.y * sy, q0.z + L.z * sz);
                size_t idx = this->myPointsTree->closestPoint(qi).getIndex();
                typename PointT::coord_type dist2 = abs(this->GetMeshPoint(idx) - qi);
                dist2 = dist2 * dist2;
                if(dist2 < bestDist2)
                {
                    bestDist2 = dist2;
                    bestIdx = idx;
                }
            }
        }
    }
    return bestIdx;
}

template <typename PointT>
std::size_t Voronoi3D<PointT>::GetPointNo(void) const
{
    return Norg_;
}

template <typename PointT>
const PointT &Voronoi3D<PointT>::GetMeshPoint(std::size_t index) const
{
    return del_.points_[index];
}

template <typename PointT>
double Voronoi3D<PointT>::GetArea(std::size_t index) const
{
    return area_[index];
}

template <typename PointT>
PointT const &Voronoi3D<PointT>::GetCellCM(std::size_t index) const
{
    return this->CM_[index];
}

template <typename PointT>
std::size_t Voronoi3D<PointT>::GetTotalFacesNumber(void) const
{
    return FaceNeighbors_.size();
}

template <typename PointT>
double Voronoi3D<PointT>::GetWidth(std::size_t index) const
{
    return std::pow(3 * volume_[index] * 0.25 / M_PI, 0.3333333333);
}

template <typename PointT>
double Voronoi3D<PointT>::GetVolume(std::size_t index) const
{
    return volume_[index];
}

template <typename PointT>
face_vec const &Voronoi3D<PointT>::GetCellFaces(std::size_t index) const
{
    return FacesInCell_[index];
}

template <typename PointT>
vector<PointT> &Voronoi3D<PointT>::accessMeshPoints(void)
{
    return del_.points_;
}

template <typename PointT>
const vector<PointT> &Voronoi3D<PointT>::getMeshPoints(void) const
{
    return del_.points_;
}

template <typename PointT>
const AllPointsMap &Voronoi3D<PointT>::GetIndicesInAllPoints(void) const
{
    return this->indicesInAllMyPoints;
}

template <typename PointT>
const std::vector<PointT> &Voronoi3D<PointT>::getAllPoints(void) const
{
    return this->allMyPoints;
}

template <typename PointT>
std::vector<PointT> &Voronoi3D<PointT>::getAllPoints(void)
{
    return this->allMyPoints;
}

template <typename PointT>
vector<std::size_t> Voronoi3D<PointT>::GetNeighbors(std::size_t index) const
{
    const size_t N = FacesInCell_[index].size();
    vector<size_t> res(N);
    for (size_t i = 0; i < N; ++i)
    {
        size_t face = FacesInCell_[index][i];
        res[i] = FaceNeighbors_[face].first == index ? FaceNeighbors_[face].second : FaceNeighbors_[face].first;
    }
    return res;
}

template <typename PointT>
void Voronoi3D<PointT>::GetNeighbors(size_t index, vector<size_t> &res) const
{
    std::size_t N = FacesInCell_[index].size();
    res.resize(N);
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
    for (std::size_t i = 0; i < N; ++i)
    {
        std::size_t face = FacesInCell_[index][i];
        res[i] = FaceNeighbors_[face].first == index ? FaceNeighbors_[face].second : FaceNeighbors_[face].first;
    }
}


template <typename PointT>
Voronoi3D<PointT>::Voronoi3D(Voronoi3D<PointT> const &other) : ll_(other.ll_), ur_(other.ur_), Norg_(other.Norg_), bigtet_(other.bigtet_),
                                                set_temp_(other.set_temp_), stack_temp_(other.stack_temp_), del_(other.del_), PointTetras_(other.PointTetras_), R_(other.R_),
                                                tetra_centers_(other.tetra_centers_), FacesInCell_(other.FacesInCell_), PointsInFace_(other.PointsInFace_),
                                                FaceNeighbors_(other.FaceNeighbors_), CM_(other.CM_), Face_CM_(other.Face_CM_), volume_(other.volume_), area_(other.area_),
                                                #ifdef MADVORO_WITH_MPI
                                                    sentprocs_(other.sentprocs_), sentpoints_(other.sentpoints_), duplicatedprocs_(other.duplicatedprocs_), duplicated_points_(other.duplicated_points_),
                                                    Nghost_(other.Nghost_), self_index_(other.self_index_),
                                                #endif // MADVORO_WITH_MPI
                                                temp_points_(std::array<PointT, 4>()), temp_points2_(std::array<PointT, 5>()), box_faces_(other.box_faces_),
                                                periodic_(other.periodic_), periodicImageTranslation_(other.periodicImageTranslation_),
                                                threadSubdomainCount_(other.threadSubdomainCount_),
                                                #ifdef MADVORO_WITH_MPI
                                                    pointsManager(other.pointsManager->clone()), indexingToSave(other.indexingToSave),
                                                    rangeFinder(other.rangeFinder), radiuses(other.radiuses), allMyPoints(other.allMyPoints), allPointsWeights(other.allPointsWeights),
                                                #endif // MADVORO_WITH_MPI
                                                indicesInAllMyPoints(other.indicesInAllMyPoints)
                                                {}

template <typename PointT>
bool Voronoi3D<PointT>::NearBoundary(std::size_t index) const
{
    std::size_t N = FacesInCell_[index].size();
    for (std::size_t i = 0; i < N; ++i)
    {
        if (BoundaryFace(FacesInCell_[index][i]))
            return true;
    }
    return false;
}

template <typename PointT>
bool Voronoi3D<PointT>::IsPointInCell(const PointT &point, size_t cellIndex, bool verbose) const
{
    if(cellIndex >= this->Norg_)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::IsPointInCell: cell index out of range");
        eo.addEntry("point", point);
        eo.addEntry("cellIndex", cellIndex);
        eo.addEntry("Norg", this->Norg_);
        throw eo;
    }
    std::optional<MadVoro::Exception::MadVoroException> verboseInfo;
    if(verbose)
    {
        verboseInfo.emplace("Voronoi3D<PointT>::IsPointInCell verbose");
        verboseInfo->addEntry("point", point);
        verboseInfo->addEntry("cellIndex", cellIndex);
        verboseInfo->addEntry("cellCenter", this->del_.points_[cellIndex]);

        PointT cellLL(std::numeric_limits<double>::max());
        PointT cellUR(std::numeric_limits<double>::lowest());
        const std::vector<PointT> &vertices = this->GetFacePoints();
        for(size_t faceIdx : this->FacesInCell_[cellIndex])
        {
            for(size_t vertIdx : this->GetAllPointsInFace()[faceIdx])
            {
                const PointT &v = vertices[vertIdx];
                cellLL.x = std::min(cellLL.x, v.x);
                cellLL.y = std::min(cellLL.y, v.y);
                cellLL.z = std::min(cellLL.z, v.z);
                cellUR.x = std::max(cellUR.x, v.x);
                cellUR.y = std::max(cellUR.y, v.y);
                cellUR.z = std::max(cellUR.z, v.z);
            }
        }
        BoundingBox<PointT> cellBox(cellLL, cellUR);  
        verboseInfo->addEntry("cellBBox", cellBox);
        verboseInfo->addEntry("is point in bounding box of cell?", cellBox.contains(point)? "yes": "no");
    }

    double width = this->GetWidth(cellIndex);
    PointT q = point;
    this->WrapPeriodicPoint(q);
    if(this->HasPeriodicBoundaries())
    {
        PointT L = this->ur_ - this->ll_;
        typename PointT::coord_type deltas[3] = {q.x - this->del_.points_[cellIndex].x, q.y - this->del_.points_[cellIndex].y, q.z - this->del_.points_[cellIndex].z};
        typename PointT::coord_type lengths[3] = {L.x, L.y, L.z};
        typename PointT::coord_type *qCoords[3] = {&q.x, &q.y, &q.z};
        for(size_t d = 0; d < 3; ++d)
        {
            if(this->periodic_[d])
            {
                *qCoords[d] -= lengths[d] * std::nearbyint(deltas[d] / lengths[d]);
            }
        }
    }
    for(size_t faceIdx : this->FacesInCell_[cellIndex])
    {
        const PointT &p1 = this->del_.points_[this->GetFaceNeighbors(faceIdx).first];
        const PointT &p2 = this->del_.points_[this->GetFaceNeighbors(faceIdx).second];
        PointT normal = (this->GetFaceNeighbors(faceIdx).second == cellIndex)? p2 - p1 : p1 - p2;
        PointT p = (p1 + p2) * 0.5;
        double dot = ScalarProd(normal, q - p);
        if(verboseInfo)
        {
            size_t neighbor = (this->GetFaceNeighbors(faceIdx).first == cellIndex)? this->GetFaceNeighbors(faceIdx).second : this->GetFaceNeighbors(faceIdx).first;
            verboseInfo->addEntry("face " + std::to_string(faceIdx) + " neighbor", neighbor);
            std::string neighborOwner = "???";
            if(neighbor < this->Norg_)
            {
                neighborOwner = "me";
            }
#ifdef MADVORO_WITH_MPI
            else
            {
                for(size_t i = 0; i < this->Nghost_.size(); i++)
                {
                    const std::vector<size_t> &ghosts = this->Nghost_[i];
                    if(std::find(ghosts.begin(), ghosts.end(), neighbor) != ghosts.end())
                    {
                        neighborOwner = "rank " + std::to_string(this->duplicatedprocs_[i]);
                        break;
                    }
                } 
            }
#endif // MADVORO_WITH_MPI
            verboseInfo->addEntry("face " + std::to_string(faceIdx) + ", neighbor " + std::to_string(neighbor) + " owner", neighborOwner);
            verboseInfo->addEntry("face " + std::to_string(faceIdx) + " dot", dot);
            verboseInfo->addEntry("face " + std::to_string(faceIdx) + " neighbor point", this->GetMeshPoint(neighbor));
            verboseInfo->addEntry("face " + std::to_string(faceIdx) + " neighbor distance", abs(this->GetMeshPoint(neighbor) - point));
        }
        if(not verboseInfo and dot < -1e-12 * width)
        {
            return false;
        }
    }
    if(verboseInfo)
    {
        throw *verboseInfo;
    }
    return true;
}

template <typename PointT>
std::pair<bool, size_t> Voronoi3D<PointT>::FindViolatedFaceNeighbor(const PointT &point, size_t cellIndex) const
{
    double width = this->GetWidth(cellIndex);
    PointT q = point;
    this->WrapPeriodicPoint(q);
    if(this->HasPeriodicBoundaries())
    {
        PointT L = this->ur_ - this->ll_;
        typename PointT::coord_type deltas[3] = {q.x - this->del_.points_[cellIndex].x, q.y - this->del_.points_[cellIndex].y, q.z - this->del_.points_[cellIndex].z};
        typename PointT::coord_type lengths[3] = {L.x, L.y, L.z};
        typename PointT::coord_type *qCoords[3] = {&q.x, &q.y, &q.z};
        for(size_t d = 0; d < 3; ++d)
        {
            if(this->periodic_[d])
            {
                *qCoords[d] -= lengths[d] * std::nearbyint(deltas[d] / lengths[d]);
            }
        }
    }
    for(size_t faceIdx : this->FacesInCell_[cellIndex])
    {
        const auto &[n1, n2] = this->GetFaceNeighbors(faceIdx);
        PointT normal = (n2 == cellIndex) ? del_.points_[n2] - del_.points_[n1]
                                          : del_.points_[n1] - del_.points_[n2];
        PointT mid = (del_.points_[n1] + del_.points_[n2]) * 0.5;
        double dot = ScalarProd(normal, q - mid);
        if(dot < -1e-12 * width)
        {
            size_t neighbor = (n1 == cellIndex) ? n2 : n1;
            return {false, neighbor};
        }
    }
    return {true, cellIndex};
}

template <typename PointT>
bool Voronoi3D<PointT>::IsPointOutsideBox(size_t index) const
{
    if(box_faces_.empty())
        return !PointInDomain(ll_, ur_, del_.points_[index]);
    else
        return !PointInPoly(box_faces_, del_.points_[index]);
}

template <typename PointT>
bool Voronoi3D<PointT>::IsPointOutsideBox(const PointT &point) const
{
    if(box_faces_.empty())
        return !PointInDomain(ll_, ur_, point);
    else
        return !PointInPoly(box_faces_, point);
}

template <typename PointT>
bool Voronoi3D<PointT>::BoundaryFace(std::size_t index) const
{
    size_t other = std::max(FaceNeighbors_[index].first, FaceNeighbors_[index].second);
    if(other >= Norg_ && IsPeriodicImage(other))
    {
        return false;
    }
    if (FaceNeighbors_[index].first >= Norg_ || FaceNeighbors_[index].second >= Norg_)
    {
#ifdef MADVORO_WITH_MPI
        if(box_faces_.empty())
        {
            if (PointInDomain(ll_, ur_, del_.points_[other]))
                return false;
            else
                return true;
        }
        else
            if(PointInPoly(box_faces_, del_.points_[other]))
                return false;
            else
#endif
            return true;
    }
    else
        return false;
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
bool Voronoi3D<PointT>::CheckContinuityOfZone(void) const
{
    std::vector<bool> reached(this->Norg_, false);
    reached[0] = true;
    std::stack<std::size_t> stack;
    stack.push(0);
    std::vector<std::size_t> neighbor_buf;
    while(not stack.empty())
    {
        size_t cell = stack.top();
        stack.pop();
        this->GetNeighbors(cell, neighbor_buf);
        for(const auto &neighbor : neighbor_buf)
        {
            if(neighbor >= this->Norg_)
            {
                continue; // ghost
            }
            if(not reached[neighbor])
            {
                reached[neighbor] = true;
                stack.push(neighbor);
            }
        }
    }
    return std::all_of(reached.cbegin(), reached.cend(), [](const bool &b){return b;});
}
#endif // MADVORO_WITH_MPI

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    vector<vector<std::size_t>> &Voronoi3D<PointT>::GetDuplicatedPoints(void)
    {
        return duplicated_points_;
    }

template <typename PointT>
    vector<vector<std::size_t>> const &Voronoi3D<PointT>::GetDuplicatedPoints(void) const
    {
        return duplicated_points_;
    }
#endif // MADVORO_WITH_MPI

template <typename PointT>
std::size_t Voronoi3D<PointT>::GetTotalPointNumber(void) const
{
    return del_.points_.size();
}

template <typename PointT>
vector<PointT> &Voronoi3D<PointT>::GetAllCM(void)
{
    return CM_;
}

template <typename PointT>
vector<PointT> Voronoi3D<PointT>::GetAllCM(void) const
{
    return CM_;
}

template <typename PointT>
void Voronoi3D<PointT>::GetNeighborNeighbors(vector<std::size_t> &result, std::size_t point) const
{
    result.clear();
    result.reserve(70);
    vector<std::size_t> neigh;
    GetNeighbors(point, neigh);
    result = neigh;
    std::size_t N = neigh.size();
    std::sort(neigh.begin(), neigh.end());
    vector<std::size_t> temp;
    for (std::size_t i = 0; i < N; ++i)
    {
        if (neigh[i] < Norg_)
        {
            GetNeighbors(neigh[i], temp);
            result.insert(result.end(), temp.begin(), temp.end());
        }
    }
    std::sort(result.begin(), result.end());
    MadVoro::ContainerOps::unique_inplace(result);
    MadVoro::ContainerOps::RemoveList_inplace(result, neigh);
    MadVoro::ContainerOps::RemoveVal(result, point);
}

template <typename PointT>
vector<boost::container::small_vector<size_t, 8>> &Voronoi3D<PointT>::GetAllPointsInFace(void)
{
    return PointsInFace_;
}

template <typename PointT>
vector<boost::container::small_vector<size_t, 8>> const& Voronoi3D<PointT>::GetAllPointsInFace(void)const
{
    return PointsInFace_;
}

template <typename PointT>
size_t &Voronoi3D<PointT>::GetPointNo(void)
{
    return Norg_;
}

template <typename PointT>
size_t Voronoi3D<PointT>::GetAllPointsNo(void) const
{
    return this->allMyPoints.size();
}

template <typename PointT>
std::vector<std::pair<size_t, size_t>> &Voronoi3D<PointT>::GetAllFaceNeighbors(void)
{
    return FaceNeighbors_;
}

template <typename PointT>
const std::vector<std::pair<size_t, size_t>> &Voronoi3D<PointT>::GetAllFaceNeighbors(void) const
{
    return FaceNeighbors_;
}

template <typename PointT>
vector<double> &Voronoi3D<PointT>::GetAllVolumes(void)
{
    return volume_;
}

template <typename PointT>
vector<double> Voronoi3D<PointT>::GetAllVolumes(void) const
{
    return volume_;
}

template <typename PointT>
PointT Voronoi3D<PointT>::Normal(std::size_t faceindex) const
{
    return del_.points_[FaceNeighbors_[faceindex].second] - del_.points_[FaceNeighbors_[faceindex].first];
}

template <typename PointT>
bool Voronoi3D<PointT>::IsGhostPoint(std::size_t index) const
{
    return index >= Norg_;
}

template <typename PointT>
const PointT &Voronoi3D<PointT>::FaceCM(std::size_t index) const
{
    return Face_CM_[index];
}

template <typename PointT>
PointT Voronoi3D<PointT>::CalcFaceVelocity(std::size_t index, PointT const &v0, PointT const &v1) const
{
    std::size_t p0 = FaceNeighbors_[index].first;
    std::size_t p1 = FaceNeighbors_[index].second;
    PointT r0 = GetMeshPoint(p0);
    PointT r1 = GetMeshPoint(p1);
    PointT r_diff = r1 - r0;
    double abs_r_diff = ScalarProd(r_diff, r_diff);

    PointT f = FaceCM(index);
    r1 += r0;
    r1 *= 0.5;
    f -= r1;
    PointT delta_w = ScalarProd((v0 - v1), f) * r_diff / abs_r_diff;
#ifdef RICH_DEBUG
    double dw_abs = fastabs(delta_w);
#endif // RICH_DEBUG
    PointT w = (v0 + v1) * 0.5;
#ifdef RICH_DEBUG
    //    double w_abs = std::max(fastabs(v0),fastabs(v1));
#endif // RICH_DEBUG
    //if (dw_abs > w_abs)
    //	delta_w *= (1 + (std::atan(dw_abs / w_abs) - 0.25 * M_PI)*2) * (w_abs / dw_abs);
#ifdef RICH_DEBUG
    if (!std::isfinite(dw_abs))
    {
        r0 = GetMeshPoint(p0);
        r1 = GetMeshPoint(p1);
        f = FaceCM(index);
        MadVoro::Exception::MadVoroException eo("Bad Face velocity");
        eo.addEntry("Face index", index);
        eo.addEntry("Neigh 0", p0);
        eo.addEntry("Neigh 1", p1);
        eo.addEntry("Neigh 0 x", r0.x);
        eo.addEntry("Neigh 0 y", r0.y);
        eo.addEntry("Neigh 0 z", r0.z);
        eo.addEntry("Neigh 0 CMx", CM_[p0].x);
        eo.addEntry("Neigh 0 CMy", CM_[p0].y);
        eo.addEntry("Neigh 0 CMz", CM_[p0].z);
        eo.addEntry("Neigh 1 x", r1.x);
        eo.addEntry("Neigh 1 y", r1.y);
        eo.addEntry("Neigh 1 z", r1.z);
        eo.addEntry("Neigh 1 CMx", CM_[p1].x);
        eo.addEntry("Neigh 1 CMy", CM_[p1].y);
        eo.addEntry("Neigh 1 CMz", CM_[p1].z);
        eo.addEntry("Face CMx", f.x);
        eo.addEntry("Face CMy", f.y);
        eo.addEntry("Face CMz", f.z);
        eo.addEntry("V0x", v0.x);
        eo.addEntry("V0y", v0.y);
        eo.addEntry("V0z", v0.z);
        eo.addEntry("V1x", v1.x);
        eo.addEntry("V1y", v1.y);
        eo.addEntry("V1z", v1.z);
        throw eo;
    }
#endif
    w += delta_w;
    return w;
}

template <typename PointT>
vector<double> &Voronoi3D<PointT>::GetAllArea(void)
{
    return area_;
}

template <typename PointT>
vector<PointT> &Voronoi3D<PointT>::GetAllFaceCM(void)
{
    return Face_CM_;
}

template <typename PointT>
vector<face_vec> &Voronoi3D<PointT>::GetAllCellFaces(void)
{
    return FacesInCell_;
}

template <typename PointT>
vector<face_vec> const& Voronoi3D<PointT>::GetAllCellFaces(void)const
{
    return FacesInCell_;
}

template <typename PointT>
vector<PointT> &Voronoi3D<PointT>::GetFacePoints(void)
{
    return tetra_centers_;
}

template <typename PointT>
vector<PointT> const &Voronoi3D<PointT>::GetFacePoints(void) const
{
    return tetra_centers_;
}

template <typename PointT>
point_vec const &Voronoi3D<PointT>::GetPointsInFace(std::size_t index) const
{
    return PointsInFace_[index];
}

template <typename PointT>
const std::pair<std::size_t, std::size_t> &Voronoi3D<PointT>::GetFaceNeighbors(std::size_t face_index) const
{
    return FaceNeighbors_[face_index];
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    vector<int> Voronoi3D<PointT>::GetDuplicatedProcs(void) const
    {
        return duplicatedprocs_;
    }

template <typename PointT>
    vector<int> Voronoi3D<PointT>::GetSentProcs(void) const
    {
        return sentprocs_;
    }

template <typename PointT>
    vector<vector<std::size_t>> const &Voronoi3D<PointT>::GetSentPoints(void) const
    {
        return sentpoints_;
    }

template <typename PointT>
    vector<std::size_t> const &Voronoi3D<PointT>::GetSelfIndex(void) const
    {
        return self_index_;
    }

template <typename PointT>
    vector<int> &Voronoi3D<PointT>::GetSentProcs(void)
    {
        return sentprocs_;
    }

template <typename PointT>
    vector<vector<std::size_t>> &Voronoi3D<PointT>::GetSentPoints(void)
    {
        return sentpoints_;
    }

template <typename PointT>
    vector<std::size_t> &Voronoi3D<PointT>::GetSelfIndex(void)
    {
        return self_index_;
    }
#endif // MADVORO_WITH_MPI

#ifdef MADVORO_WITH_MPI
template <typename PointT>
void Voronoi3D<PointT>::SetKernel(const std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> &indexing)
{
    MPI_Barrier(MPI_COMM_WORLD); // everyone should set the kernel
    this->indexingToSave = indexing;
    HilbertPointsManager<PointT, VoronoiPayload<PointT>> *hilbertPointsManager = dynamic_cast<HilbertPointsManager<PointT, VoronoiPayload<PointT>> *>(this->pointsManager.get());
    if(hilbertPointsManager == nullptr)
    {
        // points manager is not a 'HilbertPointsManager', or was not initialized yet
        return;
    }
    hilbertPointsManager->setIndexing(indexing);
}

template <typename PointT>
std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> Voronoi3D<PointT>::GetKernel() const
{
    return this->indexingToSave;
}
#endif // MADVORO_WITH_MPI

template <typename PointT>
void Voronoi3D<PointT>::SetBox(const PointT &ll, const PointT &ur)
{
    this->ll_ = ll;
    this->ur_ = ur;
    this->box_faces_ = BuildBox(this->ll_, this->ur_);
    #ifdef MADVORO_WITH_MPI
        this->pointsManager = std::make_shared<HilbertPointsManager<PointT, VoronoiPayload<PointT>>>(this->ll_, this->ur_, MPI_COMM_WORLD);
        // this->radiuses.clear();
    #endif // MADVORO_WITH_MPI
}

#ifdef MADVORO_WITH_MPI
template <typename PointT>
void Voronoi3D<PointT>::SetBox(PointT const &ll, PointT const &ur, const std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> &newIndexing)
{
    this->SetBox(ll, ur);
    this->SetKernel(newIndexing);
}

template <typename PointT>
const std::vector<double> &Voronoi3D<PointT>::GetPointsBuildWeights() const
{
    return this->allPointsWeights;
}

template <typename PointT>
const std::shared_ptr<EnvironmentAgent<PointT>> Voronoi3D<PointT>::GetEnvironmentAgent() const
{
    return this->pointsManager->getEnvironmentAgent();
}

#endif // MADVORO_WITH_MPI


template <typename PointT>
template<typename T>
void Voronoi3D<PointT>::SyncPartialBuildData(std::vector<T> &partialBuildData, std::vector<T> &allBuildData) const
{
  size_t Norg = this->GetPointNo();
  if(partialBuildData.size() < Norg)
  {
    MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::SyncPartialBuildData: Partial build data has lower size than the number of points");
    eo.addEntry("Partial build data size", partialBuildData.size());
    eo.addEntry("Number of points", Norg);
    throw eo;
  }
  const AllPointsMap &indicesInAllMyPoints = this->GetIndicesInAllPoints();

  allBuildData.resize(this->GetAllPointsNo());

  for(size_t i = 0; i < Norg; i++)
  {
      size_t pointIdx = indicesInAllMyPoints.at(i);
      allBuildData[pointIdx] = partialBuildData[i];
  }

  size_t sizeOfMeshPoints = this->getMeshPoints().size();
  partialBuildData.resize(sizeOfMeshPoints);
  for(size_t i = Norg; i < sizeOfMeshPoints; i++)
  {
      bool pointIsMine = (indicesInAllMyPoints.find(i) != indicesInAllMyPoints.cend());
      if(pointIsMine)
      {
          size_t pointIdx = indicesInAllMyPoints.at(i);
          partialBuildData[i] = allBuildData[pointIdx];
      }
  }

  #ifdef MADVORO_WITH_MPI
      // without a points manager (e.g. a thread subdomain) the build talked to no other rank
      if(this->pointsManager == nullptr)
          return;
      std::vector<std::vector<T>> incoming = MPI_exchange_data_indexed(this->GetDuplicatedProcs(), allBuildData, this->GetDuplicatedPoints());
      size_t incomingSize = incoming.size();
      const std::vector<std::vector<size_t>> &Nghost = this->GetGhostIndeces();
      assert(this->GetDuplicatedProcs().size() == Nghost.size());
      assert(incomingSize == Nghost.size());
      for (size_t i = 0; i < incomingSize; ++i)
      {
          size_t _size = incoming[i].size();
          assert(_size == Nghost[i].size());
          for (size_t j = 0; j < _size; ++j)
          {
              partialBuildData[Nghost.at(i).at(j)] = incoming[i][j];
          }
      }
  #endif // MADVORO_WITH_MPI
}



/**
 * TODO: following functions should be here?
*/

} // namespace MadVoro

#endif // VORONOI3D_HPP
