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
#include <cstdlib>
#include <numeric>
#include <cfloat>
#include <stack>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <string>
#include <sstream>
#include <cstdint>
#include <cstring>
#include <memory>
#include <set>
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
#include <omp.h>

#ifdef USE_VCL_VECTORIZATION
  #include <vectorclass.h>
#endif // USE_VCL_VECTORIZATION

#ifdef MADVORO_WITH_MPI
  #include <mpi.h>
#endif // MADVORO_WITH_MPI

#include <optional>
#include "VoronoiPayload.hpp"
#include "PartialBuildTrace.hpp"
#include "types.hpp"
#include "elementary/Face3D.hpp"
#include "delaunay/Delaunay3D.hpp"
#include "delaunay/Delaunay2D.hpp"
#include "geometry/Intersections.hpp"
#include "utils/Predicates3D.hpp"
#include <MeshDecomposer3D/hilbert/HilbertOrder3D.hpp>
#include "range/SmallRangeAgent.hpp"
#include "range/BigRangeAgent.hpp"
#include "range/FlatOctTreeFinder.hpp"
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

namespace madvoro_runtime_log_detail
{
inline bool Detailed()
{
    char const* const value = std::getenv("RICH_RUNTIME_LOG");
    return value != nullptr && std::string(value) == "detailed";
}
#ifdef MADVORO_WITH_MPI
// Detailed(), agreed over MPI_COMM_WORLD at its first (collective) call, for reductions that only feed the
// detailed log: without it they are skipped on every rank.
inline bool DetailedAgreed()
{
    static int const agreed = []()
    {
        int value = Detailed() ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        return value;
    }();
    return agreed != 0;
}
#endif
}

#ifdef TIMING
#define VORONOI_TIMING(name) auto name = std::chrono::high_resolution_clock::now()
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

#if defined(TIMING) && defined(MADVORO_WITH_MPI)
/**
 * Wall time of the stages of one parallel build. Rank 0 prints the max and the mean over ranks, since rank 0 alone hides
 * the load imbalance. Only with -DTIMING.
*/
class BuildStageTimer
{
public:
    enum Stage { Prepare, LocalDelaunay, Setup, GhostSearch, Faces, CMs, Volumes, StageCount };

    BuildStageTimer() : last_(std::chrono::high_resolution_clock::now()) {}

    void Lap(Stage stage)
    {
        const auto now = std::chrono::high_resolution_clock::now();
        seconds_[stage] += std::chrono::duration<double>(now - last_).count();
        last_ = now;
    }

    void Report(const MPI_Comm &comm) const
    {
        int rank, size;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &size);
        std::array<double, StageCount + 1> local{}, maximum{}, sum{};
        std::copy(seconds_.begin(), seconds_.end(), local.begin());
        local[StageCount] = std::accumulate(seconds_.begin(), seconds_.end(), 0.0);
        MPI_Reduce(local.data(), maximum.data(), StageCount + 1, MPI_DOUBLE, MPI_MAX, 0, comm);
        MPI_Reduce(local.data(), sum.data(), StageCount + 1, MPI_DOUBLE, MPI_SUM, 0, comm);
        if(rank != 0)
        {
            return;
        }
        static const char *names[StageCount + 1] = {"prepare", "local_delaunay", "setup", "ghost_search", "faces", "cms", "volumes", "total"};
        std::cout << "VoronoiStages [s, max/mean over " << size << " ranks]:";
        for(size_t i = 0; i <= StageCount; ++i)
        {
            std::cout << " " << names[i] << " " << maximum[i] << "/" << sum[i] / size;
        }
        std::cout << std::endl;
    }

private:
    std::array<double, StageCount> seconds_{};
    std::chrono::high_resolution_clock::time_point last_;
};
#define VORONOI_STAGE_TIMER(timer) BuildStageTimer timer
#define VORONOI_STAGE_LAP(timer, stage) timer.Lap(BuildStageTimer::stage)
#define VORONOI_STAGE_REPORT(timer, comm) timer.Report(comm)
#else
#define VORONOI_STAGE_TIMER(timer) (void)0
#define VORONOI_STAGE_LAP(timer, stage) (void)0
#define VORONOI_STAGE_REPORT(timer, comm) (void)0
#endif // TIMING && MADVORO_WITH_MPI

//! What the last BuildPlaneFaces call did on this rank
struct PlaneFaceStats
{
    size_t cells = 0;
    size_t faces = 0;
    size_t droppedEdges = 0; // in-plane edges shorter than PLANE_FACE_EDGE_TOLERANCE times their generators' distance
    size_t droppedFaces = 0; // faces towards in-plane neighbors that the cleanup removed
};

#define LARGE_POINTS_SHRINK_RADIUS_RATIO 0.95
#define PLANE_AXIS_MIRROR_LABEL (std::size_t(1) << 63) // a plane build's mirror of local point k across y = 0 has label k | this
#define PLANE_FACE_EDGE_TOLERANCE 1e-12 // BuildPlaneFaces drops in-plane edges shorter than this times their generators' distance
#define RANGE_MAX_POINTS_TO_GET 15 // 15
#define RADIUSES_GROWING_FACTOR 1.1
#define RADIUS_UNINITIALIZED -1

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
    const int minSx = periodic[0] ? -1 : 0;
    const int maxSx = periodic[0] ? 1 : 0;
    const int minSy = periodic[1] ? -1 : 0;
    const int maxSy = periodic[1] ? 1 : 0;
    const int minSz = periodic[2] ? -1 : 0;
    const int maxSz = periodic[2] ? 1 : 0;
    expanded.clear();
    expanded.reserve(baseQueries.size() * 8);
    for(const QueryDataType &baseQuery : baseQueries)
    {
        expanded.push_back(baseQuery);
        for(int sx = minSx; sx <= maxSx; ++sx)
        {
            for(int sy = minSy; sy <= maxSy; ++sy)
            {
                for(int sz = minSz; sz <= maxSz; ++sz)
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
  std::array<double, 7> partialBuildStageSeconds_{};
  size_t lastGhostIterations_ = 0;
  // Remote ghost batches the last BringGhostPointsToBuild skipped because the round's emptiness vote showed them empty
  // on every rank: [0] big (closest-point) batches, [1] small (range) batches. The same on every rank.
  std::array<size_t, 2> LastGhostSkippedBatches_{};
  // Partial-build diagnostics (SetPartialBuildTraceLevel): the level, the record of the last BuildPartiallyParallel
  // call, and the accumulators of the call in progress. Recording is active only inside BuildPartiallyParallel at a
  // level above 0; it reads clocks and local state and never adds communication.
  int PartialBuildTraceLevel_ = 0;
  bool PartialBuildTraceActive_ = false;
  PartialBuildTrace PartialBuildTrace_;
  PartialBuildTraceDetail::PrepareRecord TracePrepare_{};
  std::vector<PartialBuildTraceDetail::RoundRecord> TraceRounds_;
  // Diagnostic-only reductions in the ghost rounds: agreed at the parallel build entry (BuildPartiallyParallel);
  // in a local build the communicator is MPI_COMM_SELF, where either value is safe.
  bool detailedReductions_ = false;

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
  
  void CalcRigidCM(std::size_t face_index);

  void GetTetraCM(std::array<PointT, 4> const& points, PointT &CM)const;

  double GetTetraVolume(std::array<PointT, 4> const& points)const;

  //  void CalcCellCMVolume(std::size_t index);

  double GetRadius(const size_t &index) const;

  // Sphere the ghost search uses for a tetrahedron: its circumsphere, or with a generator plane (SetGeneratorPlane)
  // the circle where the circumsphere meets the plane. `point` is a vertex of the tetrahedron on the plane.
  PointT GetSearchCenter(const size_t &tetraIdx) const;

  double GetSearchRadius(const size_t &tetraIdx, const PointT &point) const;

  double GetMaxSearchRadius(const size_t &pointIdx) const;

  void CalcAllCM(void);

  vector<std::pair<std::size_t, std::size_t> > SerialFindIntersections(bool first_run);

  vector<std::pair<std::size_t, std::size_t> > SerialFirstIntersections(void);

  double CalcTetraRadiusCenterHiPrecision(const size_t &index) const;

  double CalcTetraRadiusCenter(const size_t &index) const;

  vector<PointT> CreateBoundaryPoints(vector<std::pair<std::size_t, std::size_t> > const& to_duplicate,
					vector<vector<size_t> > &past_duplicate);
  void BuildVoronoi(std::vector<size_t> const& order);

  void BuildPlaneFaces(void);

  void BuildLocalPlane(const std::vector<PointT> &activePoints, std::vector<size_t> &order);

  void RefreshPlaneIncidence(void);

  bool SimplexCheckBig(size_t index) const { return this->planeMesh_ ? this->plane_.Triangles()[index].checkBig : this->del_.tetras_[index].checkBig; }

  void ClearSimplexCheckBig(size_t index)
  {
      if(this->planeMesh_)
      {
          this->plane_.Triangles()[index].checkBig = false;
      }
      else
      {
          this->del_.tetras_[index].checkBig = false;
      }
  }

  void FinishFaces(size_t faceCount);

  size_t SetPointTetras(void);

  void InitialBoxBuild(std::vector<Face3D<PointT>> &box, std::vector<PointT> &normals);

  // Builds del_ from the local points; with always-mirrored faces, each point is inserted followed by its mirrors
  void BuildLocalDelaunay(const std::vector<PointT> &activePoints, std::pair<PointT, PointT> boundingBox, std::vector<size_t> &order);

  void BringSelfGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                              BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                              boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                              std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &selfIgnoreBitsets,
                              std::vector<size_t> &selfQueryScratch,
                              PartialBuildTraceDetail::RoundRecord *TraceRound = nullptr);

  void EnsureMyPointsTree() const;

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
  
  void UpdateRangeFinder(void);

  void UpdatePointsTree(const std::vector<PointT> &activePoints);
  
  #ifdef MADVORO_WITH_MPI
    std::vector<PointT> PrepareToBuildParallel(const std::vector<PointT> &allPoints, const std::vector<double> &allWeights, const std::vector<size_t> &indicesToBuild, bool suppressRebalancing, bool suppressExchange);
    void FilterRealGhostPoints();
    void UpdateDuplicatedPoints(const std::vector<int> &sentProc, const std::vector<std::vector<size_t>> &sentPoints);
    std::tuple<std::vector<PointT>, std::vector<std::vector<size_t>>, std::vector<std::vector<size_t>>> InitialGhostPointsExchange(const MPI_Comm &comm = MPI_COMM_WORLD,
        PartialBuildTraceDetail::PrepareRecord *TracePrepare = nullptr) const;
    void InitialExchange(const std::vector<PointT> &points, std::vector<int> &sentProc, std::vector<std::vector<size_t>> &sentPoints, const MPI_Comm &comm = MPI_COMM_WORLD);
    void SetGhostArray(const std::vector<int> &recvProc, const std::vector<std::vector<size_t>> &recvPoints);  
    void BringRemoteGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                      BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                                      boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                      boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                                      bool RunBigBatch = true, bool RunSmallBatch = true,
                                      PartialBuildTraceDetail::RoundRecord *TraceRound = nullptr);
    // Diagnostics: peer counts and the order digests of duplicatedprocs_, duplicated_points_ and Nghost_.
    void RecordGhostDigests(PartialBuildTraceDetail::PrepareRecord &Prepare) const;
    // Diagnostics: addresses of the environment agent and, for a distributed-oct agent, of its routing tree; returns
    // whether the agent is a distributed-oct agent. Reads only.
    bool ReadRoutingIdentity(const void *&Agent, const void *&Tree) const;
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
  // SetGeneratorPlane / SetAlwaysMirroredFaces
  bool hasGeneratorPlane_ = false;
  PointT generatorPlaneNormal_;
  double generatorPlaneOffset_ = 0;
  std::vector<size_t> alwaysMirroredFaces_;
  bool alwaysMirroredInDelaunay_ = false; // the current build inserted those mirrors with the local points
  bool planeFaces_ = false; // SetPlaneFaces
  PlaneFaceStats planeFaceStats_;
  bool planeMesh_ = false; // SetPlaneMesh
  Delaunay2D<PointT> plane_; // the in-plane triangulation of a plane build (labels: point store indices)

  mutable std::shared_ptr<OctTree<IVec>> myPointsTree;
  std::shared_ptr<MadVoro::FlatOctTreeFinder<PointT>> flatAllMyPointsTree_;
  mutable bool myPointsTreeLazyPending_ = false;
  bool myPointsTreeExpandedBounds_ = false;
  #ifdef MADVORO_WITH_MPI
    std::shared_ptr<PointsManager<PointT, VoronoiPayload<PointT>>> pointsManager;
    std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>> indexingToSave = std::shared_ptr<const Kernelization3D::IndexingKernel3D<PointT>>();
  #endif // MADVORO_WITH_MPI

  std::shared_ptr<RangeFinder<PointT>> rangeFinder;
  std::vector<PointT> allMyPoints;
  std::vector<double> allPointsWeights;
  std::vector<double> radiuses;

  // Internal mesh index -> compact allMyPoints storage index.  MadVoro's
  // range/ghost machinery must keep using this map.
  AllPointsMap indicesInAllMyPoints;
  // Public mesh index -> index in the point vector supplied to Build*.  This
  // differs from compact storage after a suppressed partial MPI exchange.
  AllPointsMap indicesInInputPoints;
  // Compact allMyPoints storage index -> Build* input index.
  std::vector<size_t> allMyPointInputIndices;


  // BarrierWaitSeconds (diagnostics only): when non-null, the seconds of the exchange's closing barrier are added.
  template<typename T>
  void SyncPartialBuildData(std::vector<T> &partialBuildData, std::vector<T> &allBuildData,
                            double *BarrierWaitSeconds = nullptr) const;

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

  // Diagnostics of BuildPartiallyParallel (PartialBuildTrace.hpp): 0 off (default), 1 aggregates, 2 detail. MadVoro
  // records the same per-rank values at levels 1 and 2; the level only tells the caller how much to report. Recording
  // adds no communication and no floating-point work to the build. The record is reset by every BuildPartiallyParallel
  // call, which then leaves exactly one attempt in it (itself) when the level is above 0 and none otherwise.
  void SetPartialBuildTraceLevel(int Level) { PartialBuildTraceLevel_ = Level; }
  int GetPartialBuildTraceLevel(void) const { return PartialBuildTraceLevel_; }
  PartialBuildTrace const& GetPartialBuildTrace() const { return PartialBuildTrace_; }

  void ReleaseMemory(void);

  /*! \brief Returns spare container capacity to the allocator.
      A rebuild on fewer points (after a load-balance repartition) leaves every
      container with the capacity of the largest mesh it ever held; the default
      conditional_shrink is compiled out, so call this after a rebuild. The mesh
      stays fully usable. */
  void ShrinkToFit(void);

  void BuildPartially(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild);

  void SetPeriodicBoundaries(bool x, bool y, bool z);

  /*! \brief Declares that every generator lies on the plane normal . x = offset (e.g. a thin wedge that mimics a 2D
    cylindrical grid). A remote generator is then inside a tetrahedron's circumsphere only if it is inside the circle
    where the sphere meets the plane, so the ghost search uses that circle. For tall, thin cells it is much smaller than
    the circumsphere. A local generator off the plane makes the build throw.
    \param normal Plane normal (any length)
    \param offset Plane offset, in units of the given normal
   */
  void SetGeneratorPlane(const PointT &normal, double offset);

  /*! \brief Box faces across which every local generator is mirrored at the start of each build, whatever its search
    sphere (e.g. the two walls of a wedge, whose mirror images bound every cell). Indices refer to the box faces.
   */
  void SetAlwaysMirroredFaces(const std::vector<size_t> &faces);

  /*! \brief Builds the faces of a wedge from the in-plane Voronoi polygons instead of the tetrahedra around each edge
    (BuildPlaneFaces): every generator on z = 0 (SetGeneratorPlane((0, 0, 1), 0)) and two always-mirrored faces, the
    walls, through the x-axis. Each cell is then its in-plane polygon, cut at y = 0, extended between the walls.
   */
  void SetPlaneFaces(bool planeFaces);

  /*! \brief Plane build of a wedge: SetPlaneFaces, and the local triangulation is the 2D Delaunay of the in-plane points
    (with each local generator's mirror across the axis y = 0) instead of the 3D Delaunay of the points and their wall
    mirrors, which is degenerate by construction (six cospherical points per in-plane triangle). The ghost search uses the
    triangles' circumcircles. The wall mirrors are still stored, at N + 4 + f N + k, as the walls' ghost points.
   */
  void SetPlaneMesh(bool planeMesh);

  //! What the last build of the plane faces did on this rank
  const PlaneFaceStats &GetPlaneFaceStats(void) const { return this->planeFaceStats_; }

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

  inline void SetPointsManager(std::shared_ptr<PointsManager<PointT, VoronoiPayload<PointT>>> pointsManager){this->pointsManager = pointsManager;};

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
  // This rank's wall seconds of the last BuildPartiallyParallel call by stage: prepare, Delaunay, point tree,
  // radii, range finder, ghost points, Voronoi (incl. centres of mass and the volume exchange); and the number of
  // ghost-point rounds.  Diagnostics only.
  const std::array<double, 7> &GetPartialBuildStageSeconds(void) const { return partialBuildStageSeconds_; }
  size_t GetLastGhostIterations(void) const { return lastGhostIterations_; }
  // Remote ghost batches skipped by the last ghost loop as globally empty: [0] big, [1] small (no communication).
  const std::array<size_t, 2> &GetLastGhostSkippedBatches(void) const { return LastGhostSkippedBatches_; }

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

  size_t GetInputIndexForAllPoint(size_t allPointIndex) const
  {
    return this->allMyPointInputIndices.at(allPointIndex);
  }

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

  const vector<vector<std::size_t>>& GetDuplicatedAllPointIndices(void) const
  {
    return duplicated_points_;
  }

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

    // Scratch buffers for the tetrahedron fan of a single Voronoi face.  A face on
    // the seam between a finely and a coarsely resolved region of the mesh can have
    // far more vertices than the inline capacity, so these have to be able to grow
    // onto the heap instead of being a hard limit.
    template <typename T>
    using face_scratch = boost::container::small_vector<T, 128>;

    template <typename PointT>
    double CleanDuplicates(face_scratch<size_t> const &indeces, const vector<PointT> &points,
                                                 boost::container::small_vector<size_t, 8> &res, double R,
                                                 face_scratch<double> &diffs,
                                                 face_scratch<PointT> &vtemp, const size_t N)
    {
        res.clear();
        diffs.resize(N);
        vtemp.resize(N);
        for (size_t i = 0; i < N; ++i)
            vtemp[i] = points[indeces[i]];
        for (size_t i = N - 1; i > 0; --i)
        {
            vtemp[i].x -= vtemp[i - 1].x;
            vtemp[i].y -= vtemp[i - 1].y;
            vtemp[i].z -= vtemp[i - 1].z;
        }
        vtemp[0] -= points[indeces[N - 1]];
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd reduction(max \
                                                     : R)
#endif
        for (size_t i = 0; i < N; ++i)
        {
            diffs[i] = ScalarProd(vtemp[i], vtemp[i]);
            R = std::max(R, diffs[i]);
        }
        for (size_t i = 0; i < N; ++i)
            if (diffs[i] > R * 1e-16)
                res.push_back(indeces[i]);
        return R;
    }

    template <typename PointT>
    bool CleanSameLine(boost::container::small_vector<size_t, 8> &indeces, vector<PointT> const& face_points, face_scratch<double> &area_vec_temp)
    {
        point_vec old;
        size_t const N = indeces.size();
        area_vec_temp.resize(N);
        double const small_fraction = 1e-14;
        // double const medium_fraction = 3e-1;
        // Find correct normal
        PointT good_normal;
        for(size_t i = 0; i < N; ++i)
        {
            area_vec_temp[i] = fastabs(CrossProduct(face_points[indeces[i]] - face_points[indeces[(N + i - 1) % N]], face_points[indeces[(i + 1) % N]] 
            - face_points[indeces[(N + i - 1) % N]]));
            old.push_back(indeces[i]);
        }

        double max_value = area_vec_temp[0];
        double second_max_value = max_value;
        size_t max_index = 0, second_max_index = 0;
        for(size_t i = 1; i < N; ++i)
        {
            if(area_vec_temp[i] > max_value)
            {
                second_max_value = max_value;
                max_value = area_vec_temp[i];
                second_max_index = max_index;
                max_index = i;
            }
            else
            {
                if(area_vec_temp[i] > second_max_value)
                {
                    second_max_value = area_vec_temp[i];
                    second_max_index = i;
                }
            }
        }

        double const area_scale = area_vec_temp[max_index];
        good_normal = CrossProduct(face_points[indeces[max_index]] - face_points[indeces[(N + max_index - 1) % N]], face_points[indeces[(max_index + 1) % N]] - face_points[indeces[(N + max_index - 1) % N]]);
        good_normal *= 1.0 / fastabs(good_normal);

        size_t Nindeces = indeces.size();
        for(size_t i = 0; i < Nindeces; ++i)
        {
            PointT normal_temp = CrossProduct(face_points[indeces[i]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]], face_points[indeces[(i + 1) % Nindeces]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]]);
            double const area = fastabs(normal_temp);
            normal_temp *= 1.0 / (100 * std::numeric_limits<double>::min() + area);
            if((area < area_scale * small_fraction) || (ScalarProd(normal_temp, good_normal) < 0.9999))
            {
                indeces.erase(indeces.begin() + i);
                if(i == indeces.size() - 1)
                    break;
                --i;
                Nindeces = indeces.size();
            }
        }

        if(Nindeces < 3)
        {
            indeces = old;
            max_index = second_max_index;
            good_normal = CrossProduct(face_points[indeces[max_index]] - face_points[indeces[(N + max_index - 1) % N]], face_points[indeces[(max_index + 1) % N]] - face_points[indeces[(N + max_index - 1) % N]]);
            good_normal *= 1.0 / fastabs(good_normal);

            for(size_t i = 0; i < Nindeces; i++)
            {
                PointT normal_temp = CrossProduct(face_points[indeces[i]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]], face_points[indeces[(i + 1) % Nindeces]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]]);
                double const area = fastabs(normal_temp);
                normal_temp *= 1.0 / area;
                if((area < area_scale * small_fraction) || ScalarProd(normal_temp, good_normal) < 0.9999)
                {
                    indeces.erase(indeces.begin() + i);
                    if(i == indeces.size() - 1)
                        break;
                    --i;
                    Nindeces = indeces.size();
                }
            }
        }

        if(Nindeces < 3)
        {
            Nindeces = N;
            indeces = old;
            MadVoro::Exception::MadVoroException eo("Bad CleanSameLine");
            eo.addEntry("N", N);
            eo.addEntry("good normal x", good_normal.x);
            eo.addEntry("good normal y", good_normal.y);
            eo.addEntry("good normal z", good_normal.z);
            for(size_t i = 0; i < N; ++i)
            {
                eo.addEntry("index", old[i]);
                eo.addEntry("area_vec_temp", area_vec_temp[i]);
                eo.addEntry("point " + std::to_string(i) + " x", face_points[indeces[i]].x);
                eo.addEntry("point " + std::to_string(i) + " y", face_points[indeces[i]].y);
                eo.addEntry("point " + std::to_string(i) + " z", face_points[indeces[i]].z);
                PointT normal_temp = CrossProduct(face_points[indeces[i]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]], face_points[indeces[(i + 1) % Nindeces]] - face_points[indeces[(Nindeces + i - 1) % Nindeces]]);
                normal_temp *= (1.0 / abs(normal_temp));
                eo.addEntry("normal " + std::to_string(i) + " x", normal_temp.x);
                eo.addEntry("normal " + std::to_string(i) + " y", normal_temp.y);
                eo.addEntry("normal " + std::to_string(i) + " z", normal_temp.z);
                eo.addEntry("dot", ScalarProd(good_normal, normal_temp));
            }
            throw eo;
        }

        return true;
    }

    template <typename PointT>
    bool CleanSameLineFast(boost::container::small_vector<size_t, 8> &indeces,
                           vector<PointT> const &face_points,
                           face_scratch<double> &area_vec_temp,
                           face_scratch<PointT> &normals_temp)
    {
        size_t const N = indeces.size();
        if(N < 3)
        {
            return CleanSameLine(indeces, face_points, area_vec_temp);
        }
        area_vec_temp.resize(N);
        normals_temp.resize(N);
        double const small_fraction = 1e-14;
        double max_value = 0.0;
        size_t max_index = 0;
        for(size_t i = 0; i < N; ++i)
        {
            PointT const &prev_pt = face_points[indeces[(N + i - 1) % N]];
            normals_temp[i] = CrossProduct(face_points[indeces[i]] - prev_pt,
                                           face_points[indeces[(i + 1) % N]] - prev_pt);
            area_vec_temp[i] = fastabs(normals_temp[i]);
            if(i == 0 || area_vec_temp[i] > max_value)
            {
                max_value = area_vec_temp[i];
                max_index = i;
            }
        }

        double const area_scale = area_vec_temp[max_index];
        if(!(area_scale > 0.0))
        {
            return CleanSameLine(indeces, face_points, area_vec_temp);
        }
        PointT good_normal = normals_temp[max_index];
        good_normal *= 1.0 / area_scale;

        double const min_guard = 100 * std::numeric_limits<double>::min();
        for(size_t i = 0; i < N; ++i)
        {
            double const area = area_vec_temp[i];
            PointT normal_temp = normals_temp[i];
            normal_temp *= 1.0 / (min_guard + area);
            if((area < area_scale * small_fraction) || (ScalarProd(normal_temp, good_normal) < 0.9999))
            {
                return CleanSameLine(indeces, face_points, area_vec_temp);
            }
        }
        return true;
    }


    template <typename PointT>

    void MakeRightHandFace(boost::container::small_vector<size_t, 8> &indeces, PointT const &point, vector<PointT> const &face_points,
                                                 face_scratch<size_t> &temp, double areascale)
    {
        PointT V1, V2;
        size_t counter = 0;
        const size_t N = indeces.size();
        V1 = face_points[indeces[counter + 1]];
        V1 -= face_points[indeces[counter]];
        double AScale = 1e-14 * areascale;
        // These loops skip degenerate edges, and the release build compiles asserts
        // out, so the bounds have to be checked explicitly: a face whose every edge
        // is below the area scale would otherwise index past `indeces`.
        while (ScalarProd(V1, V1) < AScale)
        {
            ++counter;
            if(counter >= N)
            {
                MadVoro::Exception::MadVoroException eo("MakeRightHandFace: every edge of the face is degenerate");
                eo.addEntry("N", N);
                eo.addEntry("areascale", areascale);
                eo.addEntry("first face point", face_points[indeces[0]]);
                throw eo;
            }
            V1 = face_points[indeces[(counter + 1) % N]];
            V1 -= face_points[indeces[counter % N]];
        }
        V2 = face_points[indeces[(counter + 2) % N]];
        V2 -= face_points[indeces[(counter + 1) % N]];
        while (ScalarProd(V2, V2) < AScale)
        {
            ++counter;
            if(counter >= 2 * N)
            {
                MadVoro::Exception::MadVoroException eo("MakeRightHandFace: could not find a second non degenerate edge of the face");
                eo.addEntry("N", N);
                eo.addEntry("areascale", areascale);
                eo.addEntry("first face point", face_points[indeces[0]]);
                throw eo;
            }
            V2 = face_points[indeces[(counter + 2) % N]];
            V2 -= face_points[indeces[(counter + 1) % N]];
        }
        // Do we need to flip handness?
        if (ScalarProd(CrossProduct(V1, V2), point - face_points[indeces[0]]) > 0)
        {
            const size_t Ninner = indeces.size();
            temp.resize(Ninner);
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd early_exit
#endif
            for (size_t j = 0; j < Ninner; ++j)
                temp[j] = indeces[j];
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd early_exit
#endif
            for (size_t i = 0; i < N; ++i)
                indeces[i] = temp[(N - i - 1)];
        }
    }

    size_t NextLoopTetra(Tetrahedron const &cur_tetra, size_t last_tetra, size_t N0, size_t N1)
    {
        size_t i = 0;
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
        for (; i < 4; i++)
        {
            size_t point = cur_tetra.points[i];
            if (point != N0 && point != N1 && cur_tetra.neighbors[i] != last_tetra)
                break;
        }
        if(i >= 4)
            throw MadVoro::Exception::MadVoroException("Bad NextLoopTetra");
        return cur_tetra.neighbors[i];
    }

    template <typename PointT>
    void CalcFaceAreaCM(boost::container::small_vector<size_t, 8> const &indeces, std::vector<PointT> const &allpoints,
                                            face_scratch<PointT> &points, double &Area, PointT &CM,
                                            face_scratch<double> &Atemp)
    {
        //CM.Set(0.0, 0.0, 0.0);
        size_t Nloop = indeces.size();
        points.resize(Nloop);
        Atemp.resize(Nloop);
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
        for (size_t i = 0; i < Nloop; i++)
            points[i] = allpoints[indeces[i]];
        Nloop -= 2;
        Area = 0;
        //PointT temp3, temp4, temp5;
        for (size_t i = 0; i < Nloop; i++)
        {
            //temp4.Set(points[i + 1].x - points[0].x, points[i + 1].y - points[0].y, points[i + 1].z - points[0].z);
            PointT temp4(points[i + 1].x - points[0].x, points[i + 1].y - points[0].y, points[i + 1].z - points[0].z);
            //temp5.Set(points[i + 2].x - points[0].x, points[i + 2].y - points[0].y, points[i + 2].z - points[0].z);
            PointT temp5(points[i + 2].x - points[0].x, points[i + 2].y - points[0].y, points[i + 2].z - points[0].z);
            PointT temp3;
            CrossProduct(temp4, temp5, temp3);
            Atemp[i] = 0.3333333333333333 * 0.5 * fastsqrt(ScalarProd(temp3, temp3));
        }
        double x = 0, y = 0, z = 0;
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma vector aligned
        //#pragma omp simd reduction(+:x, y, z, Area)
#endif
        for (size_t i = 0; i < Nloop; i++)
        {
            double A = Atemp[i];
            x += A * points[0].x;
            y += A * points[0].y;
            z += A * points[0].z;
            x += A * points[i + 1].x;
            y += A * points[i + 1].y;
            z += A * points[i + 1].z;
            x += A * points[i + 2].x;
            y += A * points[i + 2].y;
            z += A * points[i + 2].z;
            Area += 3.0 * A;
        }
        CM = PointT(x, y, z);
        CM *= (1.0 / (Area + std::numeric_limits<double>::min() * 100)); //prevent overflow
    }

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
    if(this->planeMesh_)
    {
        this->RefreshPlaneIncidence();
        return 0;
    }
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
                                                              indicesInAllMyPoints(), indicesInInputPoints(), allMyPointInputIndices()
{
    this->box_faces_ = BuildBox(this->ll_, this->ur_);
    #ifdef MADVORO_WITH_MPI
        // initialize points manager
        this->pointsManager = std::shared_ptr<HilbertPointsManager<PointT, VoronoiPayload<PointT>>>(new HilbertPointsManager<PointT, VoronoiPayload<PointT>>(this->ll_, this->ur_));
    #endif // MADVORO_WITH_MPI
}

template <typename PointT>
Voronoi3D<PointT>::Voronoi3D() : Voronoi3D<PointT>(PointT(), PointT())
{}

template <typename PointT>
void Voronoi3D<PointT>::CalcRigidCM(std::size_t face_index)
{
    PointT normal = normalize(del_.points_[FaceNeighbors_[face_index].first] - del_.points_[FaceNeighbors_[face_index].second]);
    std::size_t real, other;
    if (FaceNeighbors_[face_index].first >= Norg_)
    {
        real = FaceNeighbors_[face_index].second;
        other = FaceNeighbors_[face_index].first;
    }
    else
    {
        real = FaceNeighbors_[face_index].first;
        other = FaceNeighbors_[face_index].second;
    }
    CM_[other] = CM_[real] - 2 * normal * ScalarProd(normal, CM_[real] - tetra_centers_[PointsInFace_[face_index][0]]);
}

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

template <typename PointT>
PointT Voronoi3D<PointT>::GetSearchCenter(const size_t &tetraIdx) const
{
    if(this->planeMesh_)
    {
        double cx, cy, radius;
        this->plane_.Circumcircle(tetraIdx, cx, cy, radius);
        return PointT(cx, cy, 0);
    }
    this->GetRadius(tetraIdx); // computes the centre if it is not cached yet
    const PointT &center = this->tetra_centers_[tetraIdx];
    if(not this->hasGeneratorPlane_)
    {
        return center;
    }
    return center - (ScalarProd(center, this->generatorPlaneNormal_) - this->generatorPlaneOffset_) * this->generatorPlaneNormal_;
}

/**
 * Radius of the ghost-search sphere for a tetrahedron that has `point` as a vertex. With a generator plane, `point` is on
 * the plane, so it lies on the circle where the circumsphere meets the plane, and its distance from the projected centre is
 * that circle's radius. The small margin covers the round-off of the circumcentre (CalcTetraRadiusCenter accepts 1e-6).
*/
template <typename PointT>
double Voronoi3D<PointT>::GetSearchRadius(const size_t &tetraIdx, const PointT &point) const
{
    const double radius = this->GetRadius(tetraIdx);
    if(not this->hasGeneratorPlane_)
    {
        return radius;
    }
    return fastabs(this->GetSearchCenter(tetraIdx) - point) + 1e-6 * radius;
}

template <typename PointT>
double Voronoi3D<PointT>::GetMaxSearchRadius(const size_t &pointIdx) const
{
    if(not this->hasGeneratorPlane_)
    {
        return this->GetMaxRadius(pointIdx);
    }
    const PointT &point = this->del_.points_[pointIdx];
    double res = 0;
    for(const size_t &tetraIdx : PointTetras_[pointIdx])
    {
        res = std::max(res, this->GetSearchRadius(tetraIdx, point));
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
    this->periodicImageTranslation_.clear();
    this->periodicImagePhysical_.clear();
    // assert(num_points > 0);
    // Clear data
    PointTetras_.clear();
    R_.clear();
    if(num_points > 0) R_.reserve(num_points * 11);
    tetra_centers_.clear();
    if(num_points > 0) tetra_centers_.reserve(num_points * 11);
    // Voronoi Data
    del_.Clean();
    del_.InvalidateAllTetraCenters();
    FacesInCell_.clear();
    PointsInFace_.clear();
    FaceNeighbors_.clear();
    CM_.clear();
    Face_CM_.clear();
    volume_.clear();
    area_.clear();
    Norg_ = num_points;
    #ifdef MADVORO_WITH_MPI
        duplicatedprocs_.clear();
        duplicated_points_.clear();
        Nghost_.clear();
    #endif // MADVORO_WITH_MPI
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
    Voronoi3D<PointT>::InitialGhostPointsExchange(const MPI_Comm &comm,
                                                  PartialBuildTraceDetail::PrepareRecord *TracePrepare) const
{
    // Diagnostics (TracePrepare non-null): clock reads only.
    namespace Pbt = PartialBuildTraceDetail;
    Pbt::Clock::time_point TraceMark;
    if(TracePrepare != nullptr)
    {
        TraceMark = Pbt::Clock::now();
    }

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
    if(TracePrepare != nullptr)
    {
        (*TracePrepare)[Pbt::PrepareField::GhostSetupS] += Pbt::Lap(TraceMark);
    }
    MPI_Allreduce(&localHasData, &globalHasData, 1, MPI_INT, MPI_MAX, comm);
    if(TracePrepare != nullptr)
    {
        (*TracePrepare)[Pbt::PrepareField::GhostEntryVoteWaitS] += Pbt::Lap(TraceMark);
    }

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

    if(TracePrepare != nullptr)
    {
        (*TracePrepare)[Pbt::PrepareField::GhostInitialExchangeS] += Pbt::Lap(TraceMark);
        (*TracePrepare)[Pbt::PrepareField::GhostInitialPoints] += static_cast<double>(ghostPoints.size());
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

    // Diagnostics (SetPartialBuildTraceLevel): clock reads and reads of local state only.
    namespace Pbt = PartialBuildTraceDetail;
    const bool Tracing = this->PartialBuildTraceActive_;
    Pbt::PrepareRecord &TracePrepare = this->TracePrepare_;
    Pbt::Clock::time_point TraceMark;
    if(Tracing)
    {
        TraceMark = Pbt::Clock::now();
    }
    
    int canDoRebalance = ((not suppressRebalancing) and (indicesToBuild.size() == allPoints.size()))? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &canDoRebalance, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    bool allowRebalance = (canDoRebalance == 1);

    int canDoExchange = (not suppressExchange) ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &canDoExchange, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    bool allowExchange = (canDoExchange == 1);

    if(Tracing)
    {
        TracePrepare[Pbt::PrepareField::PrepReduceWaitS] += Pbt::Lap(TraceMark);
        TracePrepare[Pbt::PrepareField::PrepAllowRebalance] = allowRebalance ? 1 : 0;
        TracePrepare[Pbt::PrepareField::PrepAllowExchange] = allowExchange ? 1 : 0;
        TracePrepare[Pbt::PrepareField::PrepInputPoints] = static_cast<double>(allPoints.size());
    }

    if(suppressExchange)
        this->allPointsWeights.resize(allPoints.size(), 1.0);

    std::vector<VoronoiPayload<PointT>> payloads(allPoints.size());
    for(size_t i = 0; i < allPoints.size(); i++)
        payloads[i] = VoronoiPayload<PointT>(this->radiuses[i], this->all_CM[i]);

    const void *TraceAgentBefore = nullptr;
    const void *TraceTreeBefore = nullptr;
    if(Tracing)
    {
        TracePrepare[Pbt::PrepareField::PrepPayloadPackS] += Pbt::Lap(TraceMark);
        this->ReadRoutingIdentity(TraceAgentBefore, TraceTreeBefore);
        TracePrepare[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceMark);
    }

    PointsExchangeResult<PointT, VoronoiPayload<PointT>> exchangeResult = this->pointsManager->update(allPoints, allowExchange? allWeights : this->allPointsWeights, payloads, indicesToBuild, allowRebalance, allowExchange);

    if(Tracing)
    {
        // The routing refresh (DistributedOctEnvironmentAgent::onExchange) runs inside update(); it is seen here only
        // through its result: the same agent and tree (reused) or a new agent or tree (rebuilt).
        TracePrepare[Pbt::PrepareField::PrepPointsUpdateS] += Pbt::Lap(TraceMark);
        const void *TraceAgentAfter = nullptr;
        const void *TraceTreeAfter = nullptr;
        const bool OctAgent = this->ReadRoutingIdentity(TraceAgentAfter, TraceTreeAfter);
        const bool SameRouting = (TraceAgentAfter == TraceAgentBefore) and (TraceTreeAfter == TraceTreeBefore);
        TracePrepare[Pbt::PrepareField::PrepRoutingOctAgent] = OctAgent ? 1 : 0;
        TracePrepare[Pbt::PrepareField::PrepRoutingRebuilt] = SameRouting ? 0 : 1;
        TracePrepare[Pbt::PrepareField::PrepRoutingReused] = (OctAgent and SameRouting) ? 1 : 0;
        TracePrepare[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceMark);
    }

    const size_t exchangedPointsSize = exchangeResult.newPoints.size();
    if(exchangeResult.newWeights.size() != exchangedPointsSize ||
       exchangeResult.newPayloads.size() != exchangedPointsSize ||
       exchangeResult.newIndices.size() != exchangedPointsSize ||
       exchangeResult.participatingIndices.size() != exchangedPointsSize)
    {
        MadVoro::Exception::MadVoroException eo(
            "Voronoi3D::PrepareToBuildParallel: inconsistent point-exchange result sizes");
        eo.addEntry("Points", exchangedPointsSize);
        eo.addEntry("Weights", exchangeResult.newWeights.size());
        eo.addEntry("Payloads", exchangeResult.newPayloads.size());
        eo.addEntry("Original indices", exchangeResult.newIndices.size());
        eo.addEntry("Participation flags", exchangeResult.participatingIndices.size());
        throw eo;
    }

    this->allMyPointInputIndices.resize(exchangedPointsSize);
    if(allowExchange)
    {
        // Preserve the historical post-exchange indexing contract.  Original
        // indices received from another rank are not indices in this rank's
        // input vector.
        std::iota(this->allMyPointInputIndices.begin(),
                  this->allMyPointInputIndices.end(), size_t(0));
    }
    else
    {
        std::vector<unsigned char> seenInputIndex(allPoints.size(), 0);
        for(size_t pointIdx = 0; pointIdx < exchangedPointsSize; ++pointIdx)
        {
            const size_t inputIdx = exchangeResult.newIndices[pointIdx];
            if(inputIdx >= allPoints.size() || seenInputIndex[inputIdx] != 0)
            {
                MadVoro::Exception::MadVoroException eo(
                    "Voronoi3D::PrepareToBuildParallel: invalid suppressed-exchange input mapping");
                eo.addEntry("Compact index", pointIdx);
                eo.addEntry("Input index", inputIdx);
                eo.addEntry("Input size", allPoints.size());
                throw eo;
            }
            seenInputIndex[inputIdx] = 1;
            this->allMyPointInputIndices[pointIdx] = inputIdx;
        }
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

    assert(this->allMyPoints.size() == this->allPointsWeights.size());

    std::vector<PointT> new_points;
    this->indicesInAllMyPoints = AllPointsMap();
    this->indicesInInputPoints = AllPointsMap();
    size_t numOfSelfPoints = this->self_index_.size();

    // this loop determines the points list, and the matching indices of each point (in the points list) to the long points list
    size_t allPointsSize = this->allMyPoints.size();
    for(size_t pointIdx = 0; pointIdx < allPointsSize; pointIdx++)
    {
        if(exchangeResult.participatingIndices.at(pointIdx))
        {
            const size_t localPointIdx = new_points.size();
            this->indicesInAllMyPoints[localPointIdx] = pointIdx;
            this->indicesInInputPoints[localPointIdx] =
                this->allMyPointInputIndices.at(pointIdx);
            new_points.push_back(this->allMyPoints[pointIdx]);
        }
    }

    if(Tracing)
    {
        TracePrepare[Pbt::PrepareField::PrepResultUnpackS] += Pbt::Lap(TraceMark);
    }
    
    this->BuildInitialize(new_points.size());

    if(Tracing)
    {
        TracePrepare[Pbt::PrepareField::PrepBuildInitializeS] += Pbt::Lap(TraceMark);
        TracePrepare[Pbt::PrepareField::PrepOwnedPoints] = static_cast<double>(this->allMyPoints.size());
        TracePrepare[Pbt::PrepareField::PrepTargetPoints] = static_cast<double>(new_points.size());
    }

    return new_points;
}

template <typename PointT>
bool Voronoi3D<PointT>::ReadRoutingIdentity(const void *&Agent, const void *&Tree) const
{
    // Addresses only. A rebuilt tree or a replacement agent is constructed while the old one is still owned, so an
    // unchanged address across an update means the same object.
    const std::shared_ptr<EnvironmentAgent<PointT>> EnvAgent = this->pointsManager->getEnvironmentAgent();
    Agent = EnvAgent.get();
    Tree = nullptr;
    const DistributedOctEnvironmentAgent<PointT> *OctAgent =
        dynamic_cast<const DistributedOctEnvironmentAgent<PointT> *>(EnvAgent.get());
    if(OctAgent == nullptr)
    {
        return false;
    }
    Tree = OctAgent->getOctTree().get();
    return true;
}

template <typename PointT>
void Voronoi3D<PointT>::RecordGhostDigests(PartialBuildTraceDetail::PrepareRecord &Prepare) const
{
    // Peer j of duplicatedprocs_ is send-only when this rank received no ghost from it (Nghost_[j] empty; those peers
    // are appended by UpdateDuplicatedPoints in SentPointsContainer order) and receive-only when it sent none
    // (duplicated_points_[j] empty). Sent IDs index this rank's compact allMyPoints, received IDs are Delaunay indices.
    namespace Pbt = PartialBuildTraceDetail;
    std::uint64_t PeerOrder = 0;
    std::uint64_t PeerList = 0;
    std::uint64_t GhostIds = 0;
    std::uint64_t SendIds = 0;
    std::uint64_t RecvIds = 0;
    // Sent (peer, owned index) pairs, independent of the order of arrival; received indices depend on it.
    std::uint64_t GhostSet = 0;
    size_t SendOnly = 0;
    size_t RecvOnly = 0;
    size_t PointsSent = 0;
    size_t PointsReceived = 0;
    const std::vector<size_t> NoIds;
    const size_t Peers = this->duplicatedprocs_.size();
    for(size_t Peer = 0; Peer < Peers; ++Peer)
    {
        const std::uint64_t PeerRank = static_cast<std::uint64_t>(this->duplicatedprocs_[Peer]);
        const std::vector<size_t> &Sent =
            (Peer < this->duplicated_points_.size()) ? this->duplicated_points_[Peer] : NoIds;
        const std::vector<size_t> &Received = (Peer < this->Nghost_.size()) ? this->Nghost_[Peer] : NoIds;
        const bool IsSendOnly = Received.empty();
        SendOnly += IsSendOnly ? 1 : 0;
        RecvOnly += Sent.empty() ? 1 : 0;
        PointsSent += Sent.size();
        PointsReceived += Received.size();
        Pbt::DigestAdd(PeerList, PeerRank);
        Pbt::DigestAdd(PeerList, IsSendOnly ? 1 : 0);
        if(IsSendOnly)
        {
            Pbt::DigestAdd(PeerOrder, PeerRank);
        }
        Pbt::DigestAdd(GhostIds, PeerRank);
        Pbt::DigestAdd(GhostIds, Sent.size());
        Pbt::DigestAdd(SendIds, PeerRank);
        Pbt::DigestAdd(SendIds, Sent.size());
        for(const size_t Id : Sent)
        {
            Pbt::DigestAdd(GhostIds, Id);
            Pbt::DigestAdd(SendIds, Id);
            Pbt::SetDigestAdd(GhostSet, PeerRank, Id);
        }
        Pbt::DigestAdd(GhostIds, Received.size());
        Pbt::DigestAdd(RecvIds, PeerRank);
        Pbt::DigestAdd(RecvIds, Received.size());
        for(const size_t Id : Received)
        {
            Pbt::DigestAdd(GhostIds, Id);
            Pbt::DigestAdd(RecvIds, Id);
        }
    }
    Prepare[Pbt::PrepareField::GhostPeers] = static_cast<double>(Peers);
    Prepare[Pbt::PrepareField::GhostSendOnlyPeers] = static_cast<double>(SendOnly);
    Prepare[Pbt::PrepareField::GhostRecvOnlyPeers] = static_cast<double>(RecvOnly);
    Prepare[Pbt::PrepareField::GhostPointsReceived] = static_cast<double>(PointsReceived);
    Prepare[Pbt::PrepareField::GhostPointsSent] = static_cast<double>(PointsSent);
    Prepare[Pbt::PrepareField::PeerOrderDigest] = Pbt::DigestValue(PeerOrder);
    Prepare[Pbt::PrepareField::GhostIdDigest] = Pbt::DigestValue(GhostIds);
    Prepare[Pbt::PrepareField::PeerListDigest] = Pbt::DigestValue(PeerList);
    Prepare[Pbt::PrepareField::GhostSendIdDigest] = Pbt::DigestValue(SendIds);
    Prepare[Pbt::PrepareField::GhostRecvIdDigest] = Pbt::DigestValue(RecvIds);
    Prepare[Pbt::PrepareField::GhostSetDigest] = Pbt::DigestValue(GhostSet);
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
    (void)activePoints;
    auto start = std::chrono::high_resolution_clock::now();

    PointT width = this->ur_ - this->ll_;
    const PointT TreeLL = this->ll_ - width * 0.00001;
    const PointT TreeUR = this->ur_ + width * 0.00001;

    this->flatAllMyPointsTree_ =
        std::make_shared<MadVoro::FlatOctTreeFinder<PointT>>(this->allMyPoints, TreeLL, TreeUR);

    std::chrono::high_resolution_clock::time_point TraceSplit; // diagnostics: end of the all-owned tree
    if(this->PartialBuildTraceActive_)
    {
        TraceSplit = std::chrono::high_resolution_clock::now();
    }

    // Lazy myPointsTree: built on demand only if GetContainingCell() or periodic MockMesh() needs it.
    this->myPointsTree.reset();
    this->myPointsTreeLazyPending_ = true;
    this->myPointsTreeExpandedBounds_ = true;
    auto end = std::chrono::high_resolution_clock::now();
    if(this->PartialBuildTraceActive_)
    {
        namespace Pbt = PartialBuildTraceDetail;
        this->TracePrepare_[Pbt::PrepareField::TreeAllOwnedS] += Pbt::Seconds(TraceSplit - start);
        this->TracePrepare_[Pbt::PrepareField::TreeTargetS] += Pbt::Seconds(end - TraceSplit);
    }

    rank_t rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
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

    // Diagnostics (SetPartialBuildTraceLevel): the record is reset by every call. Recording reads clocks and local
    // state only; it is active until this call returns, also when it throws.
    namespace Pbt = PartialBuildTraceDetail;
    this->PartialBuildTrace_.Attempts.clear();
    this->PartialBuildTraceActive_ = (this->PartialBuildTraceLevel_ > 0);
    struct TraceActiveReset
    {
        bool &Active;
        ~TraceActiveReset() { Active = false; }
    } TraceActiveGuard{this->PartialBuildTraceActive_};
    const bool Tracing = this->PartialBuildTraceActive_;
    Pbt::Clock::time_point TraceMark;
    if(Tracing)
    {
        this->TracePrepare_.fill(0.0);
        this->TraceRounds_.clear();
    }

    std::chrono::high_resolution_clock::time_point start, end;
    START_TIMER_PREEMPTIVE("Prepare to build");
    VORONOI_STAGE_TIMER(stageTimer);

    start = std::chrono::high_resolution_clock::now();

    std::vector<PointT> activePoints = this->PrepareToBuildParallel(allPoints, allWeights, indicesToBuild, suppressRebalancing, suppressExchange);
    end = std::chrono::high_resolution_clock::now();
    this->partialBuildStageSeconds_.fill(0);
    this->partialBuildStageSeconds_[0] = std::chrono::duration<double>(end - start).count();
    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for preparing (hilbert tree + load balancing): " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    // Agreed here, on the world call every rank makes, and kept for the ghost rounds of this build: a local build
    // (BringGhostPointsToBuild on MPI_COMM_SELF) must not be the first caller of a world collective.
    this->detailedReductions_ = madvoro_runtime_log_detail::DetailedAgreed();
    if(this->detailedReductions_)
    {
        int myPts = static_cast<int>(activePoints.size());
        int maxPts = myPts, minPts = myPts;
        MPI_Allreduce(MPI_IN_PLACE, &maxPts, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &minPts, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(rank == 0)
            std::cout << "Post-LB point distribution: max=" << maxPts << ", min=" << minPts << std::endl;
    }
    VORONOI_STAGE_LAP(stageTimer, Prepare);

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

    order = HilbertOrder3D(activePoints);
    this->BuildLocalDelaunay(activePoints, bounding_box, order);

    // updates the radiuses array of the tetrahedra, as well as the lists for each point what tetras it belongs to
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();

    // MPI_Barrier(MPI_COMM_WORLD);

    end = std::chrono::high_resolution_clock::now();
    this->partialBuildStageSeconds_[1] = std::chrono::duration<double>(end - start).count();
    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for initial build: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }
    VORONOI_STAGE_LAP(stageTimer, LocalDelaunay);

    if(this->radiuses.size() < this->Norg_)
    {
        MadVoro::Exception::MadVoroException eo("Voronoi3D:BuildPartiallyParallel: wrong size of radiuses array");
        eo.addEntry("Rank", rank);
        eo.addEntry("radiuses.size()", this->radiuses.size());
        eo.addEntry("Norg_", this->Norg_);
        throw eo;
    }

    START_TIMER_PREEMPTIVE("Tree construction");

    start = std::chrono::high_resolution_clock::now();
    this->UpdatePointsTree(activePoints);
    this->partialBuildStageSeconds_[2] = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - start).count();
    
    if(Tracing)
    {
        // Points about to get a radius seeded from the nearest-neighbour distance (UpdateRadiuses' radius <= 0 test).
        TraceMark = Pbt::Clock::now();
        size_t SeededRadii = 0;
        for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
        {
            SeededRadii += (this->radiuses[indices.second] <= 0) ? 1 : 0;
        }
        this->TracePrepare_[Pbt::PrepareField::SeededRadii] = static_cast<double>(SeededRadii);
        this->TracePrepare_[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceMark);
    }

    START_TIMER_PREEMPTIVE("Radiuses calculation");
    start = std::chrono::high_resolution_clock::now();
    this->UpdateRadiuses(activePoints);    
    end = std::chrono::high_resolution_clock::now();
    this->partialBuildStageSeconds_[3] = std::chrono::duration<double>(end - start).count();

    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for radiuses: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    START_TIMER_PREEMPTIVE("Range agent update");

    start = std::chrono::high_resolution_clock::now();
    this->UpdateRangeFinder();
    end = std::chrono::high_resolution_clock::now();
    this->partialBuildStageSeconds_[4] = std::chrono::duration<double>(end - start).count();

    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for range agent: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }
    VORONOI_STAGE_LAP(stageTimer, Setup);

    START_TIMER_PREEMPTIVE("Bringing ghosts");

    start = std::chrono::high_resolution_clock::now();
    this->BringGhostPointsToBuild(MPI_COMM_WORLD);
    this->partialBuildStageSeconds_[5] = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - start).count();
    VORONOI_STAGE_LAP(stageTimer, GhostSearch);

    if(Tracing)
    {
        TraceMark = Pbt::Clock::now();
        this->RecordGhostDigests(this->TracePrepare_);
        this->TracePrepare_[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceMark);
    }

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
    VORONOI_STAGE_LAP(stageTimer, Faces);

    if(Tracing)
    {
        TraceMark = Pbt::Clock::now();
        this->TracePrepare_[Pbt::PrepareField::VorBuildS] += Pbt::Seconds(TraceMark - start);
    }


    // todo: why?
    // std::vector<double>().swap(this->R_);
    // std::vector<tetra_vec>().swap(this->PointTetras_);

    this->UpdateCMs();
    VORONOI_STAGE_LAP(stageTimer, CMs);

    {
        const std::vector<rank_t> &correspondents = this->GetDuplicatedProcs();
        const std::vector<std::vector<size_t>> &indices =
            this->GetDuplicatedPoints();
        // Sent-point indices come from the range finder and therefore index
        // allMyPoints.  Non-target supports have no constructed cell volume;
        // keep their compact all-point entries at zero.
        if(Tracing)
        {
            TraceMark = Pbt::Clock::now();
        }
        std::vector<double> allVolumes(this->GetAllPointsNo(), 0.0);
        for(size_t point = 0; point < this->Norg_; ++point)
            allVolumes[this->indicesInAllMyPoints.at(point)] =
                this->volume_.at(point);
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::VorVolumeFillS] += Pbt::Lap(TraceMark);
        }
        double *const TraceVolumeBarrier =
            Tracing ? &this->TracePrepare_[Pbt::PrepareField::VorVolumeExchangeBarrierS] : nullptr;
        std::vector<std::vector<double>> exchange =
            MPI_exchange_data_indexed(correspondents, allVolumes, indices, 1, TraceVolumeBarrier);
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::VorVolumeExchangeS] += Pbt::Lap(TraceMark);
        }
        const std::vector<std::vector<size_t>> &ghost_indices = this->GetGhostIndeces();
        this->volume_.resize(this->GetTotalPointNumber(), 0.0);
        for(size_t i = 0; i < correspondents.size(); ++i)
        {
            const std::vector<double> &data = exchange[i];
            for(size_t j = 0; j < data.size(); ++j)
                this->volume_.at(ghost_indices.at(i).at(j)) = data[j];
        }
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::VorVolumeScatterS] += Pbt::Lap(TraceMark);
        }
    }
    VORONOI_STAGE_LAP(stageTimer, Volumes);

    end = std::chrono::high_resolution_clock::now();
    this->partialBuildStageSeconds_[6] = std::chrono::duration<double>(end - start).count();

    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for build Voronoi from Delaunay: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }
    VORONOI_STAGE_REPORT(stageTimer, MPI_COMM_WORLD);

    if(Tracing)
    {
        // Converted to named values here, after every ghost round: nothing is assembled inside the rounds.
        TraceMark = Pbt::Clock::now();
        static_assert(Pbt::PrepareField::StageVoronoiS - Pbt::PrepareField::StagePrepareS + 1 == 7,
                      "one stage field per partialBuildStageSeconds_ entry, in order");
        for(size_t Stage = 0; Stage < this->partialBuildStageSeconds_.size(); ++Stage)
        {
            this->TracePrepare_[Pbt::PrepareField::StagePrepareS + Stage] = this->partialBuildStageSeconds_[Stage];
        }
        PartialBuildTraceAttempt &Attempt = this->PartialBuildTrace_.Attempts.emplace_back();
        Attempt.Rounds.reserve(this->TraceRounds_.size());
        for(const Pbt::RoundRecord &Round : this->TraceRounds_)
        {
            Attempt.Rounds.push_back(PartialBuildTraceRound{Pbt::NamedRound(Round)});
        }
        this->TracePrepare_[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceMark);
        Attempt.Prepare = Pbt::NamedPrepare(this->TracePrepare_);
    }

    // save the list of the real ghost points
    // this->FilterRealGhostPoints();
    return activePoints;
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
    
    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> whereNow = GetRemoteIndices(this->self_index_, this->sentprocs_, this->sentpoints_); // previous point -> holder (rank + index)
    assert(whereNow.size() == this->Norg_);
    boost::container::flat_map<size_t, std::pair<rank_t, size_t>> ghostsInfo = GetGhostInfo(this->duplicatedprocs_, this->duplicated_points_, this->Nghost_, whereNow); // previous ghost -> holder (rank + index)

    std::vector<PointT> delaunayPoints = this->del_.points_;

    std::vector<PointT> new_points;
    this->indicesInAllMyPoints = AllPointsMap();
    this->indicesInInputPoints = AllPointsMap();
    this->allMyPointInputIndices.resize(this->allMyPoints.size());
    std::iota(this->allMyPointInputIndices.begin(),
              this->allMyPointInputIndices.end(), size_t(0));

    // this loop determines the points list, and the matching indices of each point (in the points list) to the long points list
    size_t allPointsSize = this->allMyPoints.size();
    for(size_t pointIdx = 0; pointIdx < allPointsSize; pointIdx++)
    {
        this->indicesInAllMyPoints[new_points.size()] = pointIdx;
        this->indicesInInputPoints[new_points.size()] = pointIdx;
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
    if(this->planeMesh_)
    {
        this->BuildLocalPlane(new_points, order);
    }
    else
    {
        this->del_.Build(new_points, bounding_box.second, bounding_box.first, order);
    }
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

#ifdef TIMING
    auto _prof = [&](const char *label, double localTime)
    {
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
#endif

    this->UpdatePointsTree(new_points);

#ifdef TIMING
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    this->UpdateRadiuses(new_points);
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("UpdateRadiuses", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    this->UpdateRangeFinder();
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("UpdateRangeFinder", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    if(periodic)
    {
        auto periodicExtrasResult = MPI_Exchange_sparse_by_rank(periodicExtrasToBuild, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 1);
#ifdef TIMING
        _t1 = std::chrono::high_resolution_clock::now();
        _prof("PeriodicExtrasExchange", std::chrono::duration<double>(_t1 - _t0).count());
        _t0 = std::chrono::high_resolution_clock::now();
#endif
        for(const auto &[_senderRank, incomingExtras] : periodicExtrasResult)
        {
            if(this->Norg_ > 0 && !incomingExtras.empty())
            {
                this->BuildExtraTracked(incomingExtras);
            }
        }
#ifdef TIMING
        _t1 = std::chrono::high_resolution_clock::now();
        _prof("BuildExtraTracked(periodic images)", std::chrono::duration<double>(_t1 - _t0).count());
        _t0 = std::chrono::high_resolution_clock::now();
#endif
    }
    auto _mirrorsResult = MPI_Exchange_sparse_by_rank(mirrorsToSend, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 1);
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("MirrorsExchange", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    // Each old point sends every mirror among its neighbors to its new owner, so a mirror that two old cells share (a wall
    // mirror also touched through a degenerate zero-area face, or a box mirror of two cells), possibly on two old ranks,
    // arrives more than once: insert each mirror once, over all senders (a repeated point aborts the build).
    std::set<std::array<double, 3>> seenMirrors;
    std::vector<PointT> uniqueMirrors;
    for(const auto &[_senderRank, incomingMirrors] : _mirrorsResult)
    {
        for(const PointT &mirror : incomingMirrors)
        {
            // BuildLocalPlane recreated the wall mirrors: a plane build keeps only the in-plane box mirrors
            if(this->planeMesh_ and mirror.z != 0)
            {
                continue;
            }
            if(seenMirrors.insert({mirror.x, mirror.y, mirror.z}).second)
            {
                uniqueMirrors.push_back(mirror);
            }
        }
    }
    if(this->Norg_ > 0 && !uniqueMirrors.empty())
    {
        if(this->planeMesh_)
        {
            this->BuildExtraTracked(uniqueMirrors);
        }
        else
        {
            this->del_.BuildExtra(uniqueMirrors);
        }
    }
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildExtra(mirrors)", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    for(std::vector<MockMeshGhostAsk> &asksForSender : askToSend)
    {
        if(asksForSender.size() > 1)
        {
            std::sort(asksForSender.begin(), asksForSender.end());
            asksForSender.erase(std::unique(asksForSender.begin(), asksForSender.end()), asksForSender.end());
        }
    }
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildAskToSend", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    std::vector<std::pair<rank_t, std::vector<MockMeshGhostAsk>>> whatIshouldSend =
        MPI_Exchange_sparse_by_rank(askToSend, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 2);
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("AskToSendExchange", std::chrono::duration<double>(_t1 - _t0).count());
    _t0 = std::chrono::high_resolution_clock::now();
#endif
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
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("BuildSendToRanks", std::chrono::duration<double>(_t1 - _t0).count());
#endif

    // todo: first build delaunay
    size_t currentIndex = this->del_.points_.size();
    std::vector<PointT> buildExtra;

    std::vector<std::vector<size_t>> newNghost(newDuplicatedProcs.size());

#ifdef TIMING
    _t0 = std::chrono::high_resolution_clock::now();
#endif
    std::vector<std::pair<rank_t, std::vector<PointT>>> receivedByRanks =
        MPI_Exchange_sparse_by_rank(whatIShouldSendToRanks, MPI_COMM_WORLD, MPI_EXCHANGE_SPARSE_TAG + 3);
#ifdef TIMING
    _t1 = std::chrono::high_resolution_clock::now();
    _prof("FinalPointsExchange", std::chrono::duration<double>(_t1 - _t0).count());
#endif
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
        std::vector<size_t> &NghostOfRank = newNghost[idx];

        for(const PointT &point : receivedFromRank)
        {
            buildExtra.push_back(point);
            NghostOfRank.push_back(currentIndex);
            currentIndex++;
        }
    }

    if((periodic or this->planeMesh_) && !buildExtra.empty())
    {
        this->BuildExtraTracked(buildExtra);
    }
    else if(!buildExtra.empty())
    {
        this->del_.BuildExtra(buildExtra);
    }
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->del_.InvalidateAllTetraCenters();
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = this->SetPointTetras();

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

    this->UpdateCMs();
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

    PointsExchangeResult<PointT, VoronoiPayload<PointT>> exchangeResult = this->pointsManager->update(previousPoints, this->allPointsWeights, payloads, allIndices, false);

    if(this->HasPeriodicBoundaries())
    {
        this->EnsureMyPointsTree();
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

    if(this->HasPeriodicBoundaries())
    {
        this->EnsureMyPointsTree();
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
void Voronoi3D<PointT>::SetGeneratorPlane(const PointT &normal, double offset)
{
    const double length = fastabs(normal);
    if(!(length > 0))
    {
        throw MadVoro::Exception::InvalidArgumentException("SetGeneratorPlane: the normal has zero length");
    }
    this->generatorPlaneNormal_ = normal / length;
    this->generatorPlaneOffset_ = offset / length;
    this->hasGeneratorPlane_ = true;
}

template <typename PointT>
void Voronoi3D<PointT>::SetAlwaysMirroredFaces(const std::vector<size_t> &faces)
{
    this->alwaysMirroredFaces_ = faces;
}

template <typename PointT>
void Voronoi3D<PointT>::SetPlaneFaces(bool planeFaces)
{
    this->planeFaces_ = planeFaces;
}

template <typename PointT>
void Voronoi3D<PointT>::SetPlaneMesh(bool planeMesh)
{
    this->planeMesh_ = planeMesh;
    if(planeMesh)
    {
        this->planeFaces_ = true;
    }
}

/**
 * Local build of a plane mesh (SetPlaneMesh). The local generators are triangulated in the plane z = 0, followed by their
 * mirrors across the axis y = 0, which close the cells of the first row: for y >= 0 a mirror is never closer than its
 * original, so only a cell's own axis mirror bounds it and ghosts need none. Those mirrors stay out of the point store.
 * The store keeps the layout of a 3D build: the local points, four unused slots where a 3D build keeps its bounding
 * tetrahedron, then each local point's mirror across the f-th always-mirrored face at N + 4 + f N + k. The wall mirrors are
 * not triangulated, since every bisector between two in-plane points is vertical.
*/
template <typename PointT>
void Voronoi3D<PointT>::BuildLocalPlane(const std::vector<PointT> &activePoints, std::vector<size_t> &order)
{
    if(this->HasPeriodicBoundaries() or this->alwaysMirroredFaces_.size() != 2)
    {
        MadVoro::Exception::MadVoroException eo("BuildLocalPlane: a plane mesh needs two always-mirrored faces and no periodicity");
        eo.addEntry("Always-mirrored faces", this->alwaysMirroredFaces_.size());
        throw eo;
    }
    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    this->InitialBoxBuild(box, normals);
    const size_t N = activePoints.size();
    this->del_.points_ = activePoints;
    const PointT span = this->ur_ - this->ll_;
    for(size_t i = 0; i < 4; ++i)
    {
        this->del_.points_.push_back(this->ur_ + static_cast<double>(10 + i) * span);
    }
    for(const size_t &faceIdx : this->alwaysMirroredFaces_)
    {
        if(faceIdx >= box.size())
        {
            MadVoro::Exception::MadVoroException eo("BuildLocalPlane: always-mirrored face index out of range");
            eo.addEntry("Face index", faceIdx);
            eo.addEntry("Number of box faces", box.size());
            throw eo;
        }
        for(const PointT &point : activePoints)
        {
            this->del_.points_.push_back(MirrorPoint(box[faceIdx], point));
        }
    }
    this->alwaysMirroredInDelaunay_ = true;
    if(order.empty() and N > 0)
    {
        order = HilbertOrder3D(activePoints);
    }
    // In-plane points reach one box size beyond the box (mirrors across its sides) and down to -y_max (axis mirrors)
    const double width = this->ur_.x - this->ll_.x, height = this->ur_.y - this->ll_.y;
    this->plane_.Reset(this->ll_.x - width, this->ur_.x + width, this->ll_.y - height - std::abs(this->ur_.y), this->ur_.y + height);
    for(const size_t &k : order)
    {
        this->plane_.Insert(activePoints[k].x, activePoints[k].y, k);
    }
    for(const size_t &k : order)
    {
        if(activePoints[k].y != 0)
        {
            this->plane_.Insert(activePoints[k].x, -activePoints[k].y, k | PLANE_AXIS_MIRROR_LABEL);
        }
    }
}

//! A plane mesh's PointTetras_: the triangles of each local point
template <typename PointT>
void Voronoi3D<PointT>::RefreshPlaneIncidence(void)
{
    this->PointTetras_.resize(this->Norg_);
    for(tetra_vec &triangles : this->PointTetras_)
    {
        triangles.clear();
    }
    const std::vector<typename Delaunay2D<PointT>::Triangle> &triangles = this->plane_.Triangles();
    for(size_t t = 0; t < triangles.size(); ++t)
    {
        for(const size_t &vertex : triangles[t].vertices)
        {
            const size_t label = this->plane_.Label(vertex);
            if(label < this->Norg_)
            {
                this->PointTetras_[label].push_back(t);
            }
        }
    }
}

/**
 * Builds del_ from the local points. With always-mirrored faces the mirrors of every local point across those faces go
 * into the same pass, each point followed by its mirrors along the points' Hilbert order. Inserting the mirrors afterwards
 * into the layer of coplanar wedge generators re-triangulated large regions per mirror (6-15x slower, growing with the
 * number of points per rank, 2026-10-22 MirrorOrderTest); interleaved, every insertion stays local. The mirrors are
 * stored after the bounding tetrahedron, as BuildExtra would store them.
*/
template <typename PointT>
void Voronoi3D<PointT>::BuildLocalDelaunay(const std::vector<PointT> &activePoints, std::pair<PointT, PointT> boundingBox, std::vector<size_t> &order)
{
    if(this->planeMesh_)
    {
        this->BuildLocalPlane(activePoints, order);
        return;
    }
    this->alwaysMirroredInDelaunay_ = false;
    if(this->alwaysMirroredFaces_.empty() || activePoints.empty())
    {
        this->del_.Build(activePoints, boundingBox.second, boundingBox.first, order);
        return;
    }
    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    this->InitialBoxBuild(box, normals);
    const size_t N = activePoints.size(), faces = this->alwaysMirroredFaces_.size();
    std::vector<PointT> mirrors;
    mirrors.reserve(faces * N);
    for(const size_t &faceIdx : this->alwaysMirroredFaces_)
    {
        if(faceIdx >= box.size())
        {
            MadVoro::Exception::MadVoroException eo("BuildLocalDelaunay: always-mirrored face index out of range");
            eo.addEntry("Face index", faceIdx);
            eo.addEntry("Number of box faces", box.size());
            throw eo;
        }
        for(const PointT &point : activePoints)
        {
            mirrors.push_back(MirrorPoint(box[faceIdx], point));
            const PointT &mirror = mirrors.back();
            boundingBox.first.x = std::min(boundingBox.first.x, mirror.x);
            boundingBox.second.x = std::max(boundingBox.second.x, mirror.x);
            boundingBox.first.y = std::min(boundingBox.first.y, mirror.y);
            boundingBox.second.y = std::max(boundingBox.second.y, mirror.y);
            boundingBox.first.z = std::min(boundingBox.first.z, mirror.z);
            boundingBox.second.z = std::max(boundingBox.second.z, mirror.z);
        }
    }
    if(order.empty())
    {
        order = HilbertOrder3D(activePoints);
    }
    // Point k is index k, its mirror across the f-th always-mirrored face is index N + f N + k
    std::vector<size_t> combined;
    combined.reserve((faces + 1) * N);
    for(const size_t &k : order)
    {
        combined.push_back(k);
        for(size_t f = 0; f < faces; ++f)
        {
            combined.push_back(N + f * N + k);
        }
    }
    this->del_.BuildWithExtras(activePoints, mirrors, boundingBox.second, boundingBox.first, combined);
    this->alwaysMirroredInDelaunay_ = true;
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
    if(this->Norg_ == 0 || meshIndex < this->Norg_)
    {
        return meshIndex;
    }
    if(meshIndex >= this->del_.points_.size() || !this->IsPeriodicImage(meshIndex))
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
            this->EnsureMyPointsTree();
            PointT unwrapped = this->del_.points_[meshIndex];
            const PointT &translation = this->periodicImageTranslation_[meshIndex];
            unwrapped.x -= translation.x;
            unwrapped.y -= translation.y;
            unwrapped.z -= translation.z;
            PointT wrapped = unwrapped;
            this->WrapPeriodicPoint(wrapped);
            const size_t candidate = this->myPointsTree->closestPoint(wrapped).getIndex();
            if(candidate < this->Norg_ &&
               fastabs(this->del_.points_[candidate] - wrapped) <= 1e-8 * fastabs(this->ur_ - this->ll_))
            {
                cached = candidate;
            }
            else
            {
                cached = meshIndex;
            }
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
    if(this->planeMesh_)
    {
        // In-plane points (ghosts, mirrors across the box's sides) go into the triangulation; mirrors across the walls
        // are only stored
        const size_t first = this->del_.points_.size();
        this->del_.points_.insert(this->del_.points_.end(), pts.begin(), pts.end());
        if(this->HasPeriodicBoundaries())
        {
            this->periodicImageTranslation_.resize(this->del_.points_.size(), PointT());
        }
        std::vector<size_t> order(pts.size());
        std::iota(order.begin(), order.end(), 0);
        if(pts.size() > 64)
        {
            order = HilbertOrder3D(pts);
        }
        for(const size_t &j : order)
        {
            if(pts[j].z == 0)
            {
                this->plane_.Insert(pts[j].x, pts[j].y, first + j);
            }
        }
        return;
    }
    if(!this->HasPeriodicBoundaries())
    {
        this->del_.BuildExtra(pts);
        return;
    }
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
    // Diagnostics (inside a traced BuildPartiallyParallel): clock reads only.
    namespace Pbt = PartialBuildTraceDetail;
    const bool Tracing = this->PartialBuildTraceActive_;
    Pbt::Clock::time_point TraceMark;
    if(Tracing)
    {
        TraceMark = Pbt::Clock::now();
    }

    // first, calculate CM for active local points
    this->CalcAllCM(); // Now this->CM_ calculates correct CM for all active points, and maybe for more
    size_t FaceNeighborsSize = FaceNeighbors_.size();
    for(std::size_t i = 0; i < FaceNeighborsSize; ++i)
    {
        if(this->BoundaryFace(i))
        {
            this->CalcRigidCM(i);
        }
    }

    if(Tracing)
    {
        this->TracePrepare_[Pbt::PrepareField::VorCmS] += Pbt::Lap(TraceMark);
    }
    double *const TraceSyncBarrier =
        Tracing ? &this->TracePrepare_[Pbt::PrepareField::VorCentroidSyncBarrierS] : nullptr;
    this->SyncPartialBuildData(this->CM_, this->all_CM, TraceSyncBarrier);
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
    if(Tracing)
    {
        this->TracePrepare_[Pbt::PrepareField::VorCentroidSyncS] += Pbt::Lap(TraceMark);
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
            {
                this->radiuses[pointIndexAmongAll] =
                    this->flatAllMyPointsTree_->ClosestPointDistance(point, false);
            }
            else
            {
                this->radiuses[pointIndexAmongAll] = abs(this->ll_ - this->ur_);
            }
        }
    }
}

template <typename PointT>
void Voronoi3D<PointT>::UpdateRangeFinder()
{
    this->rangeFinder = this->flatAllMyPointsTree_;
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
                if(not this->SimplexCheckBig(tetraIdx))
                {
                    continue; // tetra does not need to be checked
                }
                const PointT center = this->GetSearchCenter(tetraIdx);
                double radius = this->GetSearchRadius(tetraIdx, point);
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
        this->ClearSimplexCheckBig(tetraIdx);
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
                                        std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &selfIgnoreBitsets,
                                        std::vector<size_t> &selfQueryScratch,
                                        PartialBuildTraceDetail::RoundRecord *TraceRound)
{
    std::chrono::high_resolution_clock::time_point start1, end1, start2, end2, start3, end3;

    std::vector<PointT> newPoints;
    {
        start1 = std::chrono::high_resolution_clock::now();
        for(const SmallRangeQueryData<PointT> &query : smallQueries)
        {
            const int code = ImageCode(query.imageTranslation);
            smallRangeAgent.selfAnswerBitset(
                query, selfIgnoreBitsets, this->allMyPoints.size(), selfQueryScratch);
            for(const size_t pointIdxInAll : selfQueryScratch)
            {
                const size_t localPointIdx = this->del_.points_.size() + newPoints.size();
                this->indicesInAllMyPoints[localPointIdx] = pointIdxInAll;
                this->indicesInInputPoints[localPointIdx] =
                    this->allMyPointInputIndices.at(pointIdxInAll);
                const PointT &pt = this->allMyPoints[pointIdxInAll];
                newPoints.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
            }
            numOfResultsForSmallPoints[query.pointIdx] += selfQueryScratch.size();
        }
        end1 = std::chrono::high_resolution_clock::now();
    }
    {
        start2 = std::chrono::high_resolution_clock::now();
        for(const BigRangeQueryData<PointT> &query : bigQueries)
        {
            const int code = ImageCode(query.imageTranslation);
            bigRangeAgent.selfAnswerBitset(
                query, selfIgnoreBitsets, this->allMyPoints.size(), selfQueryScratch);
            for(const size_t pointIdxInAll : selfQueryScratch)
            {
                const size_t localPointIdx = this->del_.points_.size() + newPoints.size();
                this->indicesInAllMyPoints[localPointIdx] = pointIdxInAll;
                this->indicesInInputPoints[localPointIdx] =
                    this->allMyPointInputIndices.at(pointIdxInAll);
                const PointT &pt = this->allMyPoints[pointIdxInAll];
                newPoints.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
            }
            numOfResultsForBigPoints[query.pointIdx] += selfQueryScratch.size();
        }
        end2 = std::chrono::high_resolution_clock::now();
    }

    start3 = std::chrono::high_resolution_clock::now();
    this->BuildExtraTracked(newPoints);
    end3 = std::chrono::high_resolution_clock::now();
    if(TraceRound != nullptr)
    {
        // Diagnostics: the timers above already run in every build; only their values are kept.
        namespace Pbt = PartialBuildTraceDetail;
        (*TraceRound)[Pbt::RoundField::SelfSmallSearchS] += Pbt::Seconds(end1 - start1);
        (*TraceRound)[Pbt::RoundField::SelfBigSearchS] += Pbt::Seconds(end2 - start2);
        (*TraceRound)[Pbt::RoundField::SelfInsertS] += Pbt::Seconds(end3 - start3);
        (*TraceRound)[Pbt::RoundField::SelfPointsInserted] += static_cast<double>(newPoints.size());
    }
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

#ifdef MADVORO_WITH_MPI
template <typename PointT>
    void Voronoi3D<PointT>::BringRemoteGhostPoints(const std::vector<BigRangeQueryData<PointT>> &bigQueries, const std::vector<SmallRangeQueryData<PointT>> &smallQueries,
                                        BigRangeAgent<PointT> &bigRangeAgent, SmallRangeAgent<PointT> &smallRangeAgent,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForBigPoints,
                                        boost::container::flat_map<size_t, size_t> &numOfResultsForSmallPoints,
                                        bool RunBigBatch, bool RunSmallBatch,
                                        PartialBuildTraceDetail::RoundRecord *TraceRound)
    {
        std::chrono::high_resolution_clock::time_point start1, end1, start2, end2;
        // Diagnostics (TraceRound non-null): clock reads and the agents' batch records, added after each batch.
        namespace Pbt = PartialBuildTraceDetail;
        Pbt::Clock::time_point TraceBatchEnd, TracePeerMapStart, TracePeerMapEnd;

        // A batch is skipped only when the caller's collective vote showed it empty on every rank, so every rank
        // skips it together. An executed empty batch exchanges no data and leaves nothing behind: no answers, no
        // result keys, no change to the sent-points container, and SetGhostArray/BuildExtra get only empty input.
        if((!RunBigBatch and !bigQueries.empty()) or (!RunSmallBatch and !smallQueries.empty()))
        {
            MadVoro::Exception::MadVoroException eo("Voronoi3D::BringRemoteGhostPoints: skipping a batch that has local queries");
            eo.addEntry("Local big queries", bigQueries.size());
            eo.addEntry("Local small queries", smallQueries.size());
            throw eo;
        }

        std::vector<PointT> newPoints;
        // large points queries
        if(RunBigBatch)
        {
            start1 = std::chrono::high_resolution_clock::now();
            size_t TraceCacheBefore = 0;
            size_t TraceOwnerEvalsBefore = 0;
            size_t TraceLeafEvalsBefore = 0;
            double TraceDistanceBefore = 0;
            double TraceIndexBefore = 0;
            if(TraceRound != nullptr)
            {
                TraceCacheBefore = bigRangeAgent.GetClosestRanksCacheSize();
                TraceOwnerEvalsBefore = bigRangeAgent.GetTalkAgent().GetOwnerEvaluations();
                TraceLeafEvalsBefore = bigRangeAgent.GetTalkAgent().GetLeafEvaluations();
                TraceDistanceBefore = bigRangeAgent.GetTalkAgent().GetDistanceSeconds();
                TraceIndexBefore = bigRangeAgent.GetTalkAgent().GetIndexBuildSeconds();
            }
            QueryBatchInfo<BigRangeQueryData<PointT>, PointT> bigBatchInfo = bigRangeAgent.runBatch(bigQueries);
            if(TraceRound != nullptr)
            {
                TraceBatchEnd = Pbt::Clock::now();
            }
            newPoints.reserve(bigBatchInfo.result.size());
            for(const QueryInfo<BigRangeQueryData<PointT>, PointT> &ans : bigBatchInfo.queriesAnswers)
            {
                numOfResultsForBigPoints[ans.data.pointIdx] += ans.finalResults.size();
            }
            newPoints.insert(newPoints.end(), bigBatchInfo.result.begin(), bigBatchInfo.result.end());
            if(TraceRound != nullptr)
            {
                TracePeerMapStart = Pbt::Clock::now();
            }
            this->SetGhostArray(bigRangeAgent.getRecvProc(), bigRangeAgent.getRecvPoints());
            if(TraceRound != nullptr)
            {
                TracePeerMapEnd = Pbt::Clock::now();
            }
            this->BuildExtraTracked(newPoints);
            end1 = std::chrono::high_resolution_clock::now();
            if(TraceRound != nullptr)
            {
                Pbt::RoundRecord &Round = *TraceRound;
                const size_t Base = Pbt::RoundField::BigBatchBase;
                Round[Base + Pbt::BatchField::BatchS] += Pbt::Seconds(TraceBatchEnd - start1);
                Round[Base + Pbt::BatchField::PeerMapS] += Pbt::Seconds(TracePeerMapEnd - TracePeerMapStart);
                Round[Base + Pbt::BatchField::InsertS] +=
                    Pbt::Seconds((TracePeerMapStart - TraceBatchEnd) + (end1 - TracePeerMapEnd));
                Round[Pbt::RoundField::RemoteBigPointsInserted] += static_cast<double>(newPoints.size());
                const size_t TraceCacheMisses = bigRangeAgent.GetClosestRanksCacheSize() - TraceCacheBefore;
                Round[Pbt::RoundField::BigCacheMisses] += static_cast<double>(TraceCacheMisses);
                const auto &TraceTalk = bigRangeAgent.GetTalkAgent();
                Round[Pbt::RoundField::BigOwnerEvals] += static_cast<double>(TraceTalk.GetOwnerEvaluations() - TraceOwnerEvalsBefore);
                Round[Pbt::RoundField::BigLeafEvals] += static_cast<double>(TraceTalk.GetLeafEvaluations() - TraceLeafEvalsBefore);
                Round[Pbt::RoundField::BigDistanceS] += TraceTalk.GetDistanceSeconds() - TraceDistanceBefore;
                Round[Pbt::RoundField::BigIndexBuildS] += TraceTalk.GetIndexBuildSeconds() - TraceIndexBefore;
                if(bigRangeAgent.GetBatchTrace() != nullptr)
                {
                    Pbt::AddBatchTrace(Round, Base, *bigRangeAgent.GetBatchTrace());
                }
            }
        }
        // small points queries
        if(RunSmallBatch)
        {
            start2 = std::chrono::high_resolution_clock::now();
            QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> smallBatchInfo = smallRangeAgent.runBatch(smallQueries);
            if(TraceRound != nullptr)
            {
                TraceBatchEnd = Pbt::Clock::now();
            }
            for(const QueryInfo<SmallRangeQueryData<PointT>, PointT> &ans : smallBatchInfo.queriesAnswers)
            {
                numOfResultsForSmallPoints[ans.data.pointIdx] += ans.finalResults.size();
            }
            newPoints.clear();
            newPoints.reserve(smallBatchInfo.result.size());
            newPoints.insert(newPoints.end(), smallBatchInfo.result.begin(), smallBatchInfo.result.end());
            if(TraceRound != nullptr)
            {
                TracePeerMapStart = Pbt::Clock::now();
            }
            this->SetGhostArray(smallRangeAgent.getRecvProc(), smallRangeAgent.getRecvPoints());
            if(TraceRound != nullptr)
            {
                TracePeerMapEnd = Pbt::Clock::now();
            }
            this->BuildExtraTracked(newPoints);
            end2 = std::chrono::high_resolution_clock::now();
            if(TraceRound != nullptr)
            {
                Pbt::RoundRecord &Round = *TraceRound;
                const size_t Base = Pbt::RoundField::SmallBatchBase;
                Round[Base + Pbt::BatchField::BatchS] += Pbt::Seconds(TraceBatchEnd - start2);
                Round[Base + Pbt::BatchField::PeerMapS] += Pbt::Seconds(TracePeerMapEnd - TracePeerMapStart);
                Round[Base + Pbt::BatchField::InsertS] +=
                    Pbt::Seconds((TracePeerMapStart - TraceBatchEnd) + (end2 - TracePeerMapEnd));
                Round[Pbt::RoundField::RemoteSmallPointsInserted] += static_cast<double>(newPoints.size());
                if(smallRangeAgent.GetBatchTrace() != nullptr)
                {
                    Pbt::AddBatchTrace(Round, Base, *smallRangeAgent.GetBatchTrace());
                }
            }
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
            double maxRadius = this->GetMaxSearchRadius(pointIdxInBuild);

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
        if(madvoro_runtime_log_detail::Detailed())
            std::cout << "In serial mode" << std::endl;
    }
    #endif // MADVORO_WITH_MPI

    // Diagnostics (inside a traced BuildPartiallyParallel): clock reads and local counters. Rounds are kept as plain
    // arrays and named only after the build; nothing is reduced, printed or sent for them.
    namespace Pbt = PartialBuildTraceDetail;
    #ifdef MADVORO_WITH_MPI
    const bool Tracing = this->PartialBuildTraceActive_ and !serialMode;
    #else // MADVORO_WITH_MPI
    const bool Tracing = false;
    #endif // MADVORO_WITH_MPI
    Pbt::Clock::time_point TraceMark;
    if(Tracing)
    {
        TraceMark = Pbt::Clock::now();
    }

    std::vector<Face3D<PointT>> box;
    std::vector<PointT> normals;
    this->InitialBoxBuild(box, normals);

    this->periodicImageTranslation_.clear();
    if(this->HasPeriodicBoundaries())
    {
        this->periodicImageTranslation_.resize(this->del_.points_.size(), PointT());
    }
    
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

    if(this->hasGeneratorPlane_)
    {
        // The in-plane search circles (GetSearchRadius) are only valid for generators on the plane
        const double tolerance = 1e-12 * fastabs(this->ur_ - this->ll_);
        for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
        {
            const PointT &point = this->del_.points_[indices.first];
            const double distance = ScalarProd(point, this->generatorPlaneNormal_) - this->generatorPlaneOffset_;
            if(std::abs(distance) > tolerance)
            {
                MadVoro::Exception::MadVoroException eo("BringGhostPointsToBuild: a generator is off the generator plane (SetGeneratorPlane)");
                eo.addEntry("Point", point);
                eo.addEntry("Distance from the plane", distance);
                throw eo;
            }
        }
    }

    #ifdef MADVORO_WITH_MPI
    std::vector<int> alreadyRecvProcs;
    std::optional<SentPointsContainer> optPointsContainer;
    if(not serialMode and not this->HasPeriodicBoundaries())
    {
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::GhostSetupS] += Pbt::Lap(TraceMark);
        }
        auto [ghostPointsFromLastBuild, alreadySentPoints1, alreadyRecvPoints1] =
            this->InitialGhostPointsExchange(comm, Tracing ? &this->TracePrepare_ : nullptr);
        if(Tracing)
        {
            TraceMark = Pbt::Clock::now(); // the vote and the exchange were timed inside
        }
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
        optPointsContainer.emplace(alreadySentProcs, alreadySentPoints2, this->allMyPoints.size());
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::GhostInitialInsertS] += Pbt::Lap(TraceMark);
        }
    }
    else
    {
        optPointsContainer.emplace(std::vector<int>(), std::vector<std::vector<size_t>>(),
                                   this->allMyPoints.size());
    }
    SentPointsContainer &pointsContainer = *optPointsContainer;

    // In serial or single-rank builds (e.g. BuildPartially on MPI_COMM_SELF): envAgent may be null
    // (safe -- only used by talk agent for remote queries, which never fire when sendToSelf=false and size=1).
    const std::shared_ptr<EnvironmentAgent<PointT>> envAgent = serialMode ? nullptr : this->pointsManager->getEnvironmentAgent();
    if(!serialMode && size > 1 && !envAgent)
    {
        throw MadVoro::Exception::MadVoroException("BringGhostPointsToBuild: environment agent is null");
    }
    const MPI_Comm &agentComm = serialMode ? MPI_COMM_SELF : comm;
    // Batch records for the agents (diagnostics), allocated only when tracing and declared before the agents, which
    // keep pointers to them until they are destroyed.
    std::unique_ptr<QueryBatchTrace> BigBatchTrace = Tracing ? std::make_unique<QueryBatchTrace>() : nullptr;
    std::unique_ptr<QueryBatchTrace> SmallBatchTrace = Tracing ? std::make_unique<QueryBatchTrace>() : nullptr;
    BigRangeAgent<PointT> bigRangeAgent(envAgent, pointsContainer, this->flatAllMyPointsTree_.get(), agentComm);
    SmallRangeAgent<PointT> smallRangeAgent(envAgent, pointsContainer, this->flatAllMyPointsTree_.get(), agentComm);
    if(Tracing)
    {
        bigRangeAgent.SetBatchTrace(BigBatchTrace.get());
        smallRangeAgent.SetBatchTrace(SmallBatchTrace.get());
    }
#else // MADVORO_WITH_MPI
    BigRangeAgent<PointT> bigRangeAgent(this->flatAllMyPointsTree_.get());
    SmallRangeAgent<PointT> smallRangeAgent(this->flatAllMyPointsTree_.get());
#endif // MADVORO_WITH_MPI


    #ifdef MADVORO_WITH_MPI
        MPI_Request finishedReq = MPI_REQUEST_NULL;
        // Per-round emptiness vote, summed over ranks: [0] ranks without small queries, [1] ranks without big queries.
        // A count equal to `size` means that batch is empty on every rank; both equal means the loop is finished.
        int LocalEmptyVote[2] = {0, 0};
        int GlobalEmptyVote[2] = {0, 0};
    #endif // MADVORO_WITH_MPI
    int finished;
    this->LastGhostSkippedBatches_ = {0, 0};

    // Use a set for O(1) lookup instead of O(n) linear search in the loop
    std::set<std::pair<size_t, size_t>> allMirroredSet;

    // Every local point needs its mirrors across the always-mirrored faces (SetAlwaysMirroredFaces) whatever its search
    // sphere, and with a generator plane the sphere need not reach those faces. BuildLocalDelaunay normally inserted them
    // together with the local points: record them so the search does not mirror them again, or insert them now if not.
    if(not this->alwaysMirroredFaces_.empty())
    {
        const bool insertNow = not this->alwaysMirroredInDelaunay_;
        std::vector<PointT> mirrors;
        if(insertNow)
        {
            mirrors.reserve(this->alwaysMirroredFaces_.size() * this->indicesInAllMyPoints.size());
        }
        for(const size_t &faceIdx : this->alwaysMirroredFaces_)
        {
            if(faceIdx >= box.size())
            {
                MadVoro::Exception::MadVoroException eo("BringGhostPointsToBuild: always-mirrored face index out of range");
                eo.addEntry("Face index", faceIdx);
                eo.addEntry("Number of box faces", box.size());
                throw eo;
            }
            for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
            {
                allMirroredSet.insert(std::make_pair(faceIdx, indices.first));
                if(insertNow)
                {
                    mirrors.push_back(MirrorPoint(box[faceIdx], this->del_.points_[indices.first]));
                }
            }
        }
        if(insertNow)
        {
            this->BuildExtraTracked(mirrors);
            this->R_.resize(this->del_.tetras_.size(), RADIUS_UNINITIALIZED);
            ContainerOps::conditional_shrink(this->R_);
            this->tetra_centers_.resize(this->R_.size());
            ContainerOps::conditional_shrink(this->tetra_centers_);
            this->bigtet_ = SetPointTetras();
        }
    }

    size_t iterations = 0;

    bool considerOwnPoints =
        (size == 1) or (this->Norg_ != this->allMyPoints.size()) or this->HasPeriodicBoundaries();
    std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> selfIgnoreBitsets;
    std::vector<size_t> selfQueryScratch;
    selfIgnoreBitsets[ZERO_IMAGE_CODE].Reset(this->allMyPoints.size());
    for(const std::pair<size_t, size_t> &indices : this->indicesInAllMyPoints)
    {
        selfIgnoreBitsets[ZERO_IMAGE_CODE].Set(indices.second);
    }

    // Per-round diagnostics: filled only when tracing (left unset otherwise), appended at the end of each round.
    Pbt::RoundRecord TraceRound;
    Pbt::RoundRecord *const RoundTrace = Tracing ? &TraceRound : nullptr;
    boost::container::flat_map<size_t, size_t> TraceSelfSmallResults;
    if(Tracing)
    {
        this->TracePrepare_[Pbt::PrepareField::GhostSetupS] += Pbt::Lap(TraceMark);
    }

    auto start = std::chrono::high_resolution_clock::now();
    
    START_TIMER_PREEMPTIVE("Main Loop");
    size_t total_new_points = 0;
    while(true) // loop is not really infinite (has 'break')
    {
        auto start_iter = std::chrono::high_resolution_clock::now();
        
        boost::container::flat_map<size_t, size_t> numOfResultsForSmallPoints;
        boost::container::flat_map<size_t, size_t> numOfResultsForBigPoints;

        size_t TraceLiveTetras = 0;
        Pbt::Clock::time_point TraceRoundMark;
        if(Tracing)
        {
            TraceRound.fill(0.0);
            TraceRound[Pbt::RoundField::RoundsAggregated] = 1;
            TraceRound[Pbt::RoundField::SmallPoints] = static_cast<double>(smallPoints.size());
            TraceRound[Pbt::RoundField::LargePoints] = static_cast<double>(largePoints.size());
            TraceLiveTetras = this->del_.tetras_.size() - this->del_.empty_tetras_.size();
        }
                
        size_t smallPointsNum = smallPoints.size();
        size_t largePointsNum = largePoints.size();
        #ifdef MADVORO_WITH_MPI
        // Diagnostic-only reductions (the iteration line and totals below): skipped without the detailed log.
        if (!serialMode && this->detailedReductions_)
        {
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &smallPointsNum, &smallPointsNum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &largePointsNum, &largePointsNum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
        }
        #endif // MADVORO_WITH_MPI
        iterations++;
        this->lastGhostIterations_ = iterations;
        size_t averageGP = this->del_.points_.size();
        #ifdef MADVORO_WITH_MPI
        if (!serialMode && this->detailedReductions_)
            MPI_Reduce((rank == 0)? MPI_IN_PLACE : &averageGP, &averageGP, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm);
        #endif // MADVORO_WITH_MPI

        averageGP /= size;
        totalBigQueries += largePointsNum;
        totalSmallQueries += smallPointsNum;

        if(rank == 0 && madvoro_runtime_log_detail::Detailed()) std::cout << "iteration " << iterations << " (" << smallPointsNum << " small points, " << largePointsNum << " large points, average ghost points: " << averageGP << ")" << std::endl;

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
        if(Tracing)
        {
            TraceRoundMark = Pbt::Clock::now();
            TraceRound[Pbt::RoundField::CreateBatchesS] = Pbt::Seconds(TraceRoundMark - start_iter);
            TraceRound[Pbt::RoundField::SmallQueries] = static_cast<double>(smallQueries.size());
            TraceRound[Pbt::RoundField::BigQueries] = static_cast<double>(bigQueries.size());
        }

        VORONOI_REPORT_TIMING("Creating batches and mirrors", start1, end1);

        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
        {
            // Same collective as the former finish vote (one non-blocking allreduce per round), now with the two
            // batch types counted separately. It is completed before the remote batches (below) instead of at the
            // end of the round, so every rank can skip a globally empty batch together.
            LocalEmptyVote[0] = smallQueries.empty() ? 1 : 0;
            LocalEmptyVote[1] = bigQueries.empty() ? 1 : 0;
            MPI_Iallreduce(LocalEmptyVote, GlobalEmptyVote, 2, MPI_INT, MPI_SUM, comm, &finishedReq);
        }
        else
        {
            finished = (smallQueries.empty() and bigQueries.empty())? 1 : 0;
        }
        #else // MADVORO_WITH_MPI
            finished = (smallQueries.empty() and bigQueries.empty())? 1 : 0;
        #endif // MADVORO_WITH_MPI

        if(considerOwnPoints)
        {
            this->BringSelfGhostPoints(bigQueries, smallQueries, bigRangeAgent, smallRangeAgent, numOfResultsForBigPoints,
                                       numOfResultsForSmallPoints, selfIgnoreBitsets, selfQueryScratch, RoundTrace);
        }

        #ifdef MADVORO_WITH_MPI
        if (!serialMode)
        {
            // The local self-ghost work above overlaps the vote. Every rank reads the same reduced counts, so the
            // skip decisions below are identical on all ranks. Round 1 never has big queries (CreateBatches), so its
            // big batch is always skipped; the terminating round skips both.
            if(Tracing)
            {
                TraceRound[Pbt::RoundField::VoteOverlapS] = Pbt::Lap(TraceRoundMark);
            }
            MPI_Wait(&finishedReq, MPI_STATUS_IGNORE);
            if(Tracing)
            {
                TraceRound[Pbt::RoundField::VoteWaitS] = Pbt::Lap(TraceRoundMark);
                TraceSelfSmallResults = numOfResultsForSmallPoints; // self counts, before the remote batches add theirs
                this->TracePrepare_[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceRoundMark);
            }
            const bool SmallBatchGloballyEmpty = (GlobalEmptyVote[0] == size);
            const bool BigBatchGloballyEmpty = (GlobalEmptyVote[1] == size);
            finished = (SmallBatchGloballyEmpty and BigBatchGloballyEmpty) ? size : 0;
            this->LastGhostSkippedBatches_[0] += BigBatchGloballyEmpty ? 1 : 0;
            this->LastGhostSkippedBatches_[1] += SmallBatchGloballyEmpty ? 1 : 0;
            if(Tracing)
            {
                TraceRound[Pbt::RoundField::SmallBatchRun] = SmallBatchGloballyEmpty ? 0 : 1;
                TraceRound[Pbt::RoundField::BigBatchRun] = BigBatchGloballyEmpty ? 0 : 1;
            }
            this->BringRemoteGhostPoints(bigQueries, smallQueries, bigRangeAgent, smallRangeAgent, numOfResultsForBigPoints,
                                         numOfResultsForSmallPoints, !BigBatchGloballyEmpty, !SmallBatchGloballyEmpty,
                                         RoundTrace);
        }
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
        if(Tracing)
        {
            TraceRound[Pbt::RoundField::MirrorsS] = Pbt::Seconds(end2 - start2);
            TraceRound[Pbt::RoundField::MirrorPointsInserted] = static_cast<double>(newPoints.size());
            TraceRound[Pbt::RoundField::PointTetrasS] = Pbt::Seconds(end3 - start3);
        }
        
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
            if(this->detailedReductions_)
                MPI_Allreduce(MPI_IN_PLACE, &new_points, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
        }
        #else // MADVORO_WITH_MPI
            new_points = newPoints.size();
        #endif // MADVORO_WITH_MPI

        auto end_iter = std::chrono::high_resolution_clock::now();

        if(rank == 0 && madvoro_runtime_log_detail::Detailed()) std::cout << "added new points: " << new_points << ", total time: " << std::chrono::duration<double>(end_iter - start_iter).count() << std::endl;

        size_t TraceOverflows = 0;
        if(Tracing)
        {
            // Small-query results above RANGE_MAX_POINTS_TO_GET (self and remote combined, the test of
            // DetermineNextIterationPoints), and those whose remote part alone is within the limit.
            TraceRoundMark = Pbt::Clock::now();
            size_t TraceOverflowsSelfOnly = 0;
            for(const std::pair<size_t, size_t> &PointResult : numOfResultsForSmallPoints)
            {
                if(PointResult.second <= RANGE_MAX_POINTS_TO_GET)
                {
                    continue;
                }
                ++TraceOverflows;
                const auto SelfResult = TraceSelfSmallResults.find(PointResult.first);
                const size_t SelfCount = (SelfResult == TraceSelfSmallResults.end()) ? 0 : SelfResult->second;
                TraceOverflowsSelfOnly += (PointResult.second - SelfCount <= RANGE_MAX_POINTS_TO_GET) ? 1 : 0;
            }
            TraceRound[Pbt::RoundField::Overflows] = static_cast<double>(TraceOverflows);
            TraceRound[Pbt::RoundField::OverflowsSelfOnly] = static_cast<double>(TraceOverflowsSelfOnly);
            this->TracePrepare_[Pbt::PrepareField::TraceOverheadS] += Pbt::Lap(TraceRoundMark);
        }

        std::tie(smallPoints, largePoints) = this->DetermineNextIterationPoints(iterations, firstLargeIteration, currentRadiuses, numOfResultsForSmallPoints, numOfResultsForBigPoints);

        if(Tracing)
        {
            // A small point stays small exactly when its radius grows; the others overflowed or finished.
            const Pbt::Clock::time_point TraceRoundEnd = Pbt::Clock::now();
            const size_t LiveTetras = this->del_.tetras_.size() - this->del_.empty_tetras_.size();
            TraceRound[Pbt::RoundField::DetermineNextS] = Pbt::Seconds(TraceRoundEnd - TraceRoundMark);
            TraceRound[Pbt::RoundField::RoundS] = Pbt::Seconds(TraceRoundEnd - start_iter);
            TraceRound[Pbt::RoundField::GrowthSteps] = static_cast<double>(smallPoints.size());
            const size_t TraceFinished = numOfResultsForSmallPoints.size() - TraceOverflows - smallPoints.size();
            TraceRound[Pbt::RoundField::FinishedPoints] = static_cast<double>(TraceFinished);
            TraceRound[Pbt::RoundField::NetNewTetrahedra] =
                static_cast<double>(LiveTetras) - static_cast<double>(TraceLiveTetras);
            Pbt::AppendRound(this->TraceRounds_, TraceRound);
        }

        // #ifdef MADVORO_WITH_MPI
        //     std::tie(smallPoints, largePoints) = this->DetermineNextIterationPoints(iterations, firstLargeIteration, currentRadiuses, selfSmallQueriesAnswers, selfBigQueriesAnswers, smallBatchInfo.queriesAnswers, bigBatchInfo.queriesAnswers);
        // #else // MADVORO_WITH_MPI
        // #endif // MADVORO_WITH_MPI

        // In MPI mode the vote was completed before the remote batches; `finished` is the same agreed value.
        if(finished == size)
        {
            break;
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    if(Tracing)
    {
        #ifdef MADVORO_WITH_MPI
        this->TracePrepare_[Pbt::PrepareField::RoutingLeaves] = static_cast<double>(bigRangeAgent.GetTalkAgent().GetIndexedLeafCount());
        #endif // MADVORO_WITH_MPI
        this->TracePrepare_[Pbt::PrepareField::GhostLoopS] += Pbt::Seconds(end - start);
        this->TracePrepare_[Pbt::PrepareField::GhostRounds] += static_cast<double>(iterations);
        const std::array<size_t, 2> &Skipped = this->LastGhostSkippedBatches_;
        this->TracePrepare_[Pbt::PrepareField::GhostSmallBatchesSkipped] += static_cast<double>(Skipped[1]);
        this->TracePrepare_[Pbt::PrepareField::GhostBigBatchesSkipped] += static_cast<double>(Skipped[0]);
    }
    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Time for bringing ghosts: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;
    }

    if(rank == 0 && madvoro_runtime_log_detail::Detailed())
    {
        std::cout << "Total small queries: " << totalSmallQueries << ", total big queries: " << totalBigQueries << std::endl;
        std::cout << "MADVORO_GHOST_BATCH_SKIPS rounds=" << iterations << " big_skipped=" << this->LastGhostSkippedBatches_[0] << " small_skipped=" << this->LastGhostSkippedBatches_[1] << std::endl;
    }
    
    START_TIMER_PREEMPTIVE("Organizing sent/recv and ghosts arrays");
    #ifdef MADVORO_WITH_MPI   
    if (!serialMode)
    {     
        const std::vector<std::vector<size_t>> &sentPoints = pointsContainer.getSentData();
        const std::vector<int> &sentProc = pointsContainer.getSentProc();

        // calculate this->duplicated_points_
        if(Tracing)
        {
            TraceMark = Pbt::Clock::now();
        }
        this->UpdateDuplicatedPoints(sentProc, sentPoints);
        if(Tracing)
        {
            this->TracePrepare_[Pbt::PrepareField::GhostFinalPeerMapS] += Pbt::Lap(TraceMark);
        }
        // SetGhostArray() adds every receive peer and
        // UpdateDuplicatedPoints() adds every send peer.  Their union is
        // symmetric across ranks even when only one direction carries data.
        // Do not reduce it to the historical local intersection: partial
        // builds legitimately have one-way geometric support, and removing
        // that peer loses Nghost_ ownership and makes later exchanges
        // asymmetric.  Zero-length reverse messages are valid.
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
void Voronoi3D<PointT>::CalcAllCM(void)
{
    std::array<PointT, 4> tetra;
    size_t Nfaces = FaceNeighbors_.size();
    assert(Nfaces == 0 or Nfaces >= 4);
    PointT vtemp;
    std::vector<PointT> vectemp;
    double vol;
    for (size_t i = 0; i < Nfaces; ++i)
    {
        size_t N0 = FaceNeighbors_[i].first;
        size_t N1 = FaceNeighbors_[i].second;
        size_t Npoints = PointsInFace_[i].size();
        vectemp.resize(Npoints);
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
        for (size_t j = 0; j < Npoints; ++j)
            vectemp[j] = tetra_centers_[PointsInFace_[i][j]];
        Npoints -= 2;
        tetra[0] = vectemp[0];

        for (std::size_t j = 0; j < Npoints; ++j)
        {
            tetra[1] = vectemp[j + 1];
            tetra[2] = vectemp[j + 2];
            if (N1 < Norg_)
            {
                tetra[3] = del_.points_[N1];
                vol = std::abs(GetTetraVolume(tetra));
                GetTetraCM(tetra, vtemp);
                volume_[N1] += vol;
                vtemp *= vol;
                CM_[N1] += vtemp;
            }
            tetra[3] = del_.points_[N0];
            vol = std::abs(GetTetraVolume(tetra));
            GetTetraCM(tetra, vtemp);
            volume_[N0] += vol;
            vtemp *= vol;
            CM_[N0] += vtemp;
        }
    }
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
    //#pragma vector aligned
#pragma omp simd
#endif
    for (size_t i = 0; i < Norg_; ++i)
        CM_[i] *= (1.0 / volume_[i]);
    // Recalc points with high aspect ratio
    for (size_t i = 0; i < Norg_; ++i)
    {
        if (fastabs(CM_[i] - del_.points_[i]) > 0.4 * GetWidth(i))
        {
            tetra[3] = CM_[i];
            CM_[i] = PointT();
            volume_[i] = 0;
            Nfaces = FacesInCell_[i].size();
            for (size_t k = 0; k < Nfaces; ++k)
            {
                size_t Face = FacesInCell_[i][k];
                size_t Npoints = PointsInFace_[Face].size();
                tetra[0] = tetra_centers_[PointsInFace_[Face][0]];
                for (std::size_t j = 0; j < Npoints - 2; ++j)
                {
                    tetra[1] = tetra_centers_[PointsInFace_[Face][j + 1]];
                    tetra[2] = tetra_centers_[PointsInFace_[Face][j + 2]];
                    double vol2 = std::abs(GetTetraVolume(tetra));
                    volume_[i] += vol2;
                    GetTetraCM(tetra, vtemp);
                    CM_[i] += vol2 * vtemp;
                }
            }
            CM_[i] *= (1.0 / volume_[i]);
        }
    }
}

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
    allMyPointInputIndices.shrink_to_fit();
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
    ContainerOps::release_container_memory(indicesInInputPoints);
    ContainerOps::release_container_memory(allMyPointInputIndices);
    ContainerOps::release_container_memory(periodicImageTranslation_);
    ContainerOps::release_container_memory(periodicImagePhysical_);
    del_.ReleaseMemory();
    flatAllMyPointsTree_.reset();
    myPointsTreeLazyPending_ = false;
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
    if(this->planeMesh_)
    {
        throw MadVoro::Exception::MadVoroException("BuildNoBox: not available for a plane mesh (SetPlaneMesh)");
    }
    assert(points.size() > 0);
    // Clear data
    PointTetras_.clear();
    R_.clear();
    R_.reserve(points.size());
    tetra_centers_.clear();
    tetra_centers_.reserve(points.size() * 7);
    del_.Clean();
    del_.InvalidateAllTetraCenters();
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
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd
#endif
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

    CalcAllCM();
    CM_.resize(del_.points_.size());
    ContainerOps::conditional_shrink(CM_);
    for (std::size_t i = 0; i < FaceNeighbors_.size(); ++i)
        if (BoundaryFace(i))
            CalcRigidCM(i);
}

template <typename PointT>
void Voronoi3D<PointT>::BuildPartially(const std::vector<PointT> &allPoints, const std::vector<size_t> &indicesToBuild)
{
    std::vector<unsigned char> requested(allPoints.size(), 0);
    for(size_t const pointIdx : indicesToBuild)
    {
        if(pointIdx >= allPoints.size())
        {
            MadVoro::Exception::MadVoroException eo(
                "Voronoi3D::BuildPartially: requested index is outside allPoints");
            eo.addEntry("Requested index", pointIdx);
            eo.addEntry("All points size", allPoints.size());
            throw eo;
        }
        if(requested[pointIdx] != 0)
        {
            MadVoro::Exception::MadVoroException eo(
                "Voronoi3D::BuildPartially: requested indices contain a duplicate");
            eo.addEntry("Duplicate index", pointIdx);
            throw eo;
        }
        requested[pointIdx] = 1;
    }

    if(this->radiuses.size() < allPoints.size())
    {
        this->radiuses.resize(allPoints.size(), RADIUS_UNINITIALIZED);
    }
    
    if(this->all_CM.size() < allPoints.size())
    {
        this->all_CM.resize(allPoints.size());
    }
    
    this->allMyPoints = allPoints;
    this->allMyPointInputIndices.resize(allPoints.size());
    std::iota(this->allMyPointInputIndices.begin(),
              this->allMyPointInputIndices.end(), size_t(0));
    // this->radiuses.resize(allPoints.size(), RADIUS_UNINITIALIZED);
    std::vector<PointT> activePoints = MadVoro::ContainerOps::VectorValues(allPoints, indicesToBuild);
    
    size_t pointsCounter = 0;
    this->indicesInAllMyPoints = AllPointsMap();
    this->indicesInInputPoints = AllPointsMap();
    for(const size_t &pointIdx : indicesToBuild)
    {
        // The map is always partial/local build index -> index in allPoints.
        this->indicesInAllMyPoints[pointsCounter] = pointIdx;
        this->indicesInInputPoints[pointsCounter] = pointIdx;
        pointsCounter++;
    }

    this->BuildInitialize(activePoints.size());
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
        this->BuildLocalDelaunay(activePoints, bounding_box, order);
    }        
    // updates the radiuses array of the tetrahedra, as well as the lists for each point what tetras it belongs to
    this->R_.resize(this->del_.tetras_.size());
    ContainerOps::conditional_shrink(this->R_);
    // std::fill(this->R_.begin(), this->R_.end(), RADIUS_UNINITIALIZED);
    this->tetra_centers_.resize(this->R_.size());
    ContainerOps::conditional_shrink(this->tetra_centers_);
    this->bigtet_ = SetPointTetras();
    
    end = std::chrono::high_resolution_clock::now();
    if(madvoro_runtime_log_detail::Detailed())
        std::cout << "Time for initial build: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;

    start = std::chrono::high_resolution_clock::now();
    this->flatAllMyPointsTree_ =
        std::make_shared<MadVoro::FlatOctTreeFinder<PointT>>(this->allMyPoints, this->ll_, this->ur_);

    // Lazy myPointsTree: built on demand only if GetContainingCell() or periodic MockMesh() needs it.
    this->myPointsTree.reset();
    this->myPointsTreeLazyPending_ = true;
    this->myPointsTreeExpandedBounds_ = false;

    this->UpdateRadiuses(activePoints);

    this->UpdateRangeFinder();
    
    end = std::chrono::high_resolution_clock::now();

    if(madvoro_runtime_log_detail::Detailed())
        std::cout << "Time for data structures initialization: " << std::chrono::duration<double>(end - start).count() << " seconds" << std::endl;

    #ifdef MADVORO_WITH_MPI
        this->BringGhostPointsToBuild(MPI_COMM_SELF);
    #else // MADVORO_WITH_MPI
        this->BringGhostPointsToBuild(); 
    #endif // MADVORO_WITH_MPI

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

template <typename PointT>
void Voronoi3D<PointT>::BuildVoronoi(std::vector<size_t> const &order)
{
    if(this->planeFaces_)
    {
        this->BuildPlaneFaces();
        return;
    }
    FacesInCell_.resize(Norg_);
    area_.resize(Norg_ * 10);
    Face_CM_.resize(Norg_ * 10);
    FaceNeighbors_.resize(Norg_ * 10);
    PointsInFace_.resize(Norg_ * 10);

    face_scratch<size_t> temp, temp3;
    // Build all voronoi points (skipping tetrahedra whose circumcenter was already cached and stayed valid)
    std::size_t Ntetra = del_.tetras_.size();
    for (size_t i = 0; i < Ntetra; ++i)
    {
        if (ShouldCalcTetraRadius(del_.tetras_[i], Norg_) && !del_.IsTetraCenterValid(i))
        {
            CalcTetraRadiusCenter(i);
            del_.MarkTetraCenterValid(i);
        }
    }
    // Organize the faces and assign them to cells
    face_scratch<double> diffs, Atempvec;

    size_t FaceCounter = 0;
    std::vector<std::uint32_t> NeighStamp(del_.points_.size(), std::uint32_t{0});
    std::uint32_t CurStamp = 0u;
    point_vec *temp_points_in_face;
    face_scratch<PointT> clean_vec;
    face_scratch<double> area_vec_temp;
    face_scratch<PointT> normals_temp;

    //std::vector<PointT, boost::alignment::aligned_allocator<PointT, 32> > clean_vec;
    for (size_t i = 0; i < Norg_; ++i)
    {
        ++CurStamp;
        if (CurStamp == 0u)
        {
            std::fill(NeighStamp.begin(), NeighStamp.end(), std::uint32_t{0});
            CurStamp = 1u;
        }
        size_t point = order[i];
        size_t ntet = PointTetras_[point].size();
        // for each point loop over its tetras
        for (size_t j = 0; j < ntet; ++j)
        {
            const size_t tetcheck = PointTetras_[point][j];
            for (size_t k = 0; k < 4; ++k)
            {
                size_t point_other = del_.tetras_[tetcheck].points[k];
                if (point_other != point && point_other > point)
                {
                    // Did we already build this face?
                    const bool NotSeen = (point_other >= NeighStamp.size()) || (NeighStamp[point_other] != CurStamp);
                    if (NotSeen)
                    {
                        // Find all tetras for face.  The fan grows onto the heap when a
                        // face has more vertices than the inline capacity, which happens
                        // where a coarse cell borders a finely resolved region.  The walk
                        // only ends by returning to its first tetrahedron, so a Delaunay
                        // with inconsistent neighbour links would otherwise never stop.
                        temp.clear();
                        temp.push_back(tetcheck);
                        size_t next_check = NextLoopTetra(del_.tetras_[tetcheck], tetcheck, point, point_other);
                        size_t cur_check = next_check;
                        size_t last_check = tetcheck;
                        while (next_check != tetcheck)
                        {
                            if(temp.size() > PointTetras_[point].size())
                            {
                                MadVoro::Exception::MadVoroException eo("Voronoi3D:BuildVoronoi: the tetrahedron fan around a face visited more tetrahedra than the point has");
                                eo.addEntry("point", point);
                                eo.addEntry("point_other", point_other);
                                eo.addEntry("Norg", Norg_);
                                eo.addEntry("first tetra", tetcheck);
                                eo.addEntry("current tetra", cur_check);
                                eo.addEntry("fan size", temp.size());
                                eo.addEntry("tetras of point", PointTetras_[point].size());
                                eo.addEntry("Point", del_.points_[point]);
                                eo.addEntry("Point other", del_.points_[point_other]);
                                eo.addEntry("distance", abs(del_.points_[point] - del_.points_[point_other]));
                                throw eo;
                            }
                            Tetrahedron const &tet_check = del_.tetras_[cur_check];
                            temp.push_back(cur_check);
                            next_check = NextLoopTetra(tet_check, last_check, point, point_other);
                            last_check = cur_check;
                            cur_check = next_check;
                        }
                        const size_t temp_size = temp.size();
                        // Is face too small?
                        if (temp_size < 3)
                            continue;
                        temp_points_in_face = &PointsInFace_[FaceCounter];
                        //temp_points_in_face->reserve(8);
                        double Asize = CleanDuplicates(temp, tetra_centers_, *temp_points_in_face, ScalarProd(del_.points_[point] - del_.points_[point_other], del_.points_[point] - del_.points_[point_other]), diffs, clean_vec, temp_size);
                        if (temp_points_in_face->size() < 3)
                            continue;
                        CalcFaceAreaCM(*temp_points_in_face, tetra_centers_, clean_vec, area_[FaceCounter],
                                                     Face_CM_[FaceCounter], Atempvec);
                        if (area_[FaceCounter] < (Asize * ((IsPointOutsideBox(point_other) && !IsPeriodicImage(point_other)) ? 1e-14 : 1e-15)))
                            continue;
                        if (point_other >= Norg_ && point_other < (Norg_ + 4))
                        {
                            MadVoro::Exception::MadVoroException eo("Neighboring big tet point");
                            eo.addEntry("point", point);
                            eo.addEntry("point_other", point_other);
                            eo.addEntry("Norg", Norg_);
                            eo.addEntry("Bounding Box", std::make_pair(this->ll_, this->ur_));
                            eo.addEntry("bigtet v0", this->del_.points_[Norg_]);
                            eo.addEntry("bigtet v1", this->del_.points_[Norg_ + 1]);
                            eo.addEntry("bigtet v2", this->del_.points_[Norg_ + 2]);
                            eo.addEntry("bigtet v3", this->del_.points_[Norg_ + 3]);
                            throw eo;
                        }
                        // Make faces right handed
                        MakeRightHandFace(*temp_points_in_face, del_.points_[point], tetra_centers_, temp3, area_[FaceCounter]);
                        try
                        {
                            CleanSameLineFast(*temp_points_in_face, tetra_centers_, area_vec_temp, normals_temp);
                        }
                        catch(MadVoro::Exception::MadVoroException &eo)
                        {
                            eo.addEntry("Points0", del_.points_[point]);
                            eo.addEntry("Points1", del_.points_[point_other]);
                            eo.addEntry("diff", abs(del_.points_[point] - del_.points_[point_other]));
                            eo.addEntry("Asize", Asize);
                            continue;
                        }
                        FaceNeighbors_[FaceCounter].first = point;
                        FaceNeighbors_[FaceCounter].second = point_other;

                        FacesInCell_[point].push_back(FaceCounter);
                        if (point_other < Norg_)
                        {
                            FacesInCell_[point_other].push_back(FaceCounter);
                        }
                        if (point_other < NeighStamp.size())
                        {
                            NeighStamp[point_other] = CurStamp;
                        }
                        ++FaceCounter;
                        // realloc memory if needed
                        if (FaceCounter == FaceNeighbors_.size())
                        {
                            area_.resize(static_cast<size_t>(static_cast<double>(area_.size()) * 1.25));
                            Face_CM_.resize(static_cast<size_t>(static_cast<double>(Face_CM_.size()) * 1.25));
                            FaceNeighbors_.resize(static_cast<size_t>(static_cast<double>(FaceNeighbors_.size()) * 1.25));
                            PointsInFace_.resize(static_cast<size_t>(static_cast<double>(PointsInFace_.size()) * 1.25));
                        }
                    }
                }
            }
        }
    }

    this->FinishFaces(FaceCounter);
}

/**
 * Projects each face centroid onto the bisector plane of its two generators (this prevents large face velocities for
 * close by points) and trims the face arrays to the faces built.
*/
template <typename PointT>
void Voronoi3D<PointT>::FinishFaces(size_t faceCount)
{
    PointT mid, norm;
    for (size_t i = 0; i < faceCount; ++i)
    {
        mid = del_.points_[FaceNeighbors_[i].first];
        mid += del_.points_[FaceNeighbors_[i].second];
        mid *= 0.5;
        norm = del_.points_[FaceNeighbors_[i].second];
        norm -= del_.points_[FaceNeighbors_[i].first];
        Face_CM_[i] -= ScalarProd(Face_CM_[i] - mid, norm) * norm / ScalarProd(norm, norm);
    }

    area_.resize(faceCount);
    ContainerOps::conditional_shrink(area_);
    Face_CM_.resize(faceCount);
    ContainerOps::conditional_shrink(Face_CM_);
    FaceNeighbors_.resize(faceCount);
    ContainerOps::conditional_shrink(FaceNeighbors_);
    PointsInFace_.resize(faceCount);
    ContainerOps::conditional_shrink(PointsInFace_);
    for(size_t i = 0; i < Norg_; ++i)
    {
        ContainerOps::conditional_shrink(FacesInCell_[i]);
    }
}

/**
 * Faces of a wedge (SetPlaneFaces). Every generator lies on z = 0 and the walls, two always-mirrored faces, pass through
 * the x-axis, so a cell is its in-plane Voronoi polygon, cut at the axis y = 0, extended between the walls: its vertices
 * lifted onto each wall give the faces towards in-plane neighbors (planar quadrilaterals, triangles where a vertex is on
 * the axis) and its two wall faces. The polygon is cut out by the bisectors of the in-plane points of the cell's
 * tetrahedra: a 3D Delaunay edge between two points of the plane is a 2D Delaunay edge (the trace of its empty sphere is
 * an empty circle). The ring of tetrahedra around each edge, which BuildVoronoi walks, passes in the wedge through six
 * cospherical points per in-plane triangle and leaves faces that are zero in exact geometry.
 * A face between two local cells is built once, from the lower index, and an in-plane edge shorter than
 * PLANE_FACE_EDGE_TOLERANCE times the distance between its generators is dropped (cocircular generators give edges of
 * round-off length; the test is in the plane, so it does not depend on the height of the face).
*/
template <typename PointT>
void Voronoi3D<PointT>::BuildPlaneFaces(void)
{
    constexpr size_t axisEdge = std::numeric_limits<size_t>::max(), openEdge = axisEdge - 1;
    if(not this->hasGeneratorPlane_ or this->generatorPlaneNormal_.x != 0 or this->generatorPlaneNormal_.y != 0
        or this->generatorPlaneOffset_ != 0 or this->alwaysMirroredFaces_.size() != 2 or this->HasPeriodicBoundaries())
    {
        MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: needs the generator plane z = 0, two always-mirrored faces and no periodicity");
        eo.addEntry("Generator plane", this->hasGeneratorPlane_);
        eo.addEntry("Always-mirrored faces", this->alwaysMirroredFaces_.size());
        throw eo;
    }
    // Wall planes: the same face vertices and normal as MirrorPoint, so the lifted vertices lie on the planes the mirrors
    // were reflected across
    std::array<const Face3D<PointT>*, 2> walls;
    std::array<PointT, 2> wallNormals;
    for(size_t f = 0; f < 2; ++f)
    {
        if(this->alwaysMirroredFaces_[f] >= this->box_faces_.size())
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: always-mirrored face index out of range");
            eo.addEntry("Face index", this->alwaysMirroredFaces_[f]);
            eo.addEntry("Number of box faces", this->box_faces_.size());
            throw eo;
        }
        walls[f] = &this->box_faces_[this->alwaysMirroredFaces_[f]];
        const PointT &origin = walls[f]->vertices[0];
        PointT normal = CrossProduct(walls[f]->vertices[1] - origin, walls[f]->vertices[2] - origin);
        wallNormals[f] = normal / abs(normal);
        // The cross product leaves ~1e-20 in the x component of the normal of a wall built from the x-axis
        if(std::abs(wallNormals[f].x) > 1e-12 or std::abs(wallNormals[f].z) < 1e-12 or origin.y != 0 or origin.z != 0)
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a wall does not pass through the x-axis");
            eo.addEntry("Face index", this->alwaysMirroredFaces_[f]);
            eo.addEntry("Normal", wallNormals[f]);
            eo.addEntry("First vertex", origin);
            throw eo;
        }
    }
    // Where the vertical line through (x, y) meets wall f; exactly z = 0 on the axis
    auto lift = [&walls, &wallNormals](size_t f, double x, double y)
    {
        const PointT &origin = walls[f]->vertices[0];
        const PointT &normal = wallNormals[f];
        const double z = y == 0 ? 0.0 : origin.z - (normal.x * (x - origin.x) + normal.y * (y - origin.y)) / normal.z;
        return PointT(x, y, z);
    };

    FacesInCell_.resize(Norg_);
    area_.resize(Norg_ * 10);
    Face_CM_.resize(Norg_ * 10);
    FaceNeighbors_.resize(Norg_ * 10);
    PointsInFace_.resize(Norg_ * 10);
    this->planeFaceStats_ = PlaneFaceStats();
    this->planeFaceStats_.cells = Norg_;

    face_scratch<size_t> ring, temp3;
    face_scratch<double> diffs, Atempvec, area_vec_temp;
    face_scratch<PointT> clean_vec;
    std::vector<size_t> inPlane;
    std::vector<std::array<double, 2>> polygon, clipped;
    std::vector<size_t> labels, clippedLabels;
    size_t faceCounter = 0;

    // Adds the face between local cell `first` and `second` through the face points ring[0..n), after the same cleanup as
    // BuildVoronoi; returns false if the cleanup leaves no face
    auto addFace = [&](size_t first, size_t second)
    {
        point_vec &pointsInFace = PointsInFace_[faceCounter];
        const PointT d = del_.points_[first] - del_.points_[second];
        CleanDuplicates(ring, tetra_centers_, pointsInFace, ScalarProd(d, d), diffs, clean_vec, ring.size());
        if(pointsInFace.size() < 3)
        {
            return false;
        }
        CalcFaceAreaCM(pointsInFace, tetra_centers_, clean_vec, area_[faceCounter], Face_CM_[faceCounter], Atempvec);
        if(not (area_[faceCounter] > 0))
        {
            return false;
        }
        MakeRightHandFace(pointsInFace, del_.points_[first], tetra_centers_, temp3, area_[faceCounter]);
        try
        {
            CleanSameLine(pointsInFace, tetra_centers_, area_vec_temp);
        }
        catch(MadVoro::Exception::MadVoroException &)
        {
            return false;
        }
        FaceNeighbors_[faceCounter] = std::make_pair(first, second);
        FacesInCell_[first].push_back(faceCounter);
        if(second < Norg_)
        {
            FacesInCell_[second].push_back(faceCounter);
        }
        ++faceCounter;
        if(faceCounter == FaceNeighbors_.size())
        {
            area_.resize(static_cast<size_t>(static_cast<double>(area_.size()) * 1.25));
            Face_CM_.resize(static_cast<size_t>(static_cast<double>(Face_CM_.size()) * 1.25));
            FaceNeighbors_.resize(static_cast<size_t>(static_cast<double>(FaceNeighbors_.size()) * 1.25));
            PointsInFace_.resize(static_cast<size_t>(static_cast<double>(PointsInFace_.size()) * 1.25));
        }
        return true;
    };

    for(size_t cell = 0; cell < Norg_; ++cell)
    {
        const PointT &point = del_.points_[cell];
        if(point.z != 0)
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a generator is off the plane z = 0");
            eo.addEntry("Cell", cell);
            eo.addEntry("Point", point);
            throw eo;
        }
        // In-plane points and the cell's own wall mirrors among the vertices of its tetrahedra; the other points off the
        // plane are other cells' wall mirrors
        const std::array<PointT, 2> ownMirrors = {MirrorPoint(*walls[0], point), MirrorPoint(*walls[1], point)};
        std::array<size_t, 2> mirrorIndices = {axisEdge, axisEdge};
        inPlane.clear();
        if(this->planeMesh_)
        {
            // The vertices of the cell's triangles (the axis mirrors and the starting triangle's corners have labels
            // beyond the point store) and the wall mirrors where BuildLocalPlane stored them
            for(const size_t &triangleIdx : PointTetras_[cell])
            {
                for(const size_t &vertex : this->plane_.Triangles()[triangleIdx].vertices)
                {
                    const size_t label = this->plane_.Label(vertex);
                    if(label != cell and label < del_.points_.size())
                    {
                        inPlane.push_back(label);
                    }
                }
            }
            for(size_t f = 0; f < 2; ++f)
            {
                const size_t index = Norg_ + 4 + f * Norg_ + cell;
                if(index < del_.points_.size() and del_.points_[index] == ownMirrors[f])
                {
                    mirrorIndices[f] = index;
                }
            }
        }
        for(const size_t &tetraIdx : PointTetras_[cell])
        {
            if(this->planeMesh_)
            {
                break;
            }
            for(const size_t &other : del_.tetras_[tetraIdx].points)
            {
                if(other == cell or (other >= Norg_ and other < Norg_ + 4))
                {
                    continue;
                }
                const PointT &otherPoint = del_.points_[other];
                if(otherPoint.z == 0)
                {
                    inPlane.push_back(other);
                }
                for(size_t f = 0; f < 2; ++f)
                {
                    if(otherPoint == ownMirrors[f])
                    {
                        mirrorIndices[f] = other;
                    }
                }
            }
        }
        std::sort(inPlane.begin(), inPlane.end());
        inPlane.erase(std::unique(inPlane.begin(), inPlane.end()), inPlane.end());
        if(mirrorIndices[0] == axisEdge or mirrorIndices[1] == axisEdge or inPlane.empty())
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a cell lacks its wall mirrors or in-plane neighbors");
            eo.addEntry("Cell", cell);
            eo.addEntry("Point", point);
            eo.addEntry("Upper mirror found", mirrorIndices[0] != axisEdge);
            eo.addEntry("Lower mirror found", mirrorIndices[1] != axisEdge);
            eo.addEntry("In-plane neighbors", inPlane.size());
            throw eo;
        }

        // Cut the polygon out of a rectangle on the axis that contains it (a Voronoi vertex can be farther than the
        // farthest neighbor, hence the factor; a side of the rectangle that survives means the cell is not closed)
        double reach = 0;
        for(const size_t &other : inPlane)
        {
            reach = std::max(reach, std::hypot(del_.points_[other].x - point.x, del_.points_[other].y - point.y));
        }
        // In the plane mesh the cell's Voronoi vertices are the circumcentres of its triangles, and with flat triangles
        // they are much farther than 10 neighbour distances (a nearly collinear row of generators at the hot slab edge,
        // 2026-10-22: circumradius 0.026 next to neighbours 1.2e-3 away), so the rectangle covers them too
        double vertexReach = 0;
        if(this->planeMesh_)
        {
            for(const size_t &triangleIdx : PointTetras_[cell])
            {
                double cx = 0, cy = 0, radius = 0;
                this->plane_.Circumcircle(triangleIdx, cx, cy, radius);
                vertexReach = std::max(vertexReach, std::hypot(cx - point.x, cy - point.y));
            }
        }
        const double half = std::max(10 * reach, 2 * vertexReach);
        polygon = {{point.x - half, 0}, {point.x + half, 0}, {point.x + half, point.y + half}, {point.x - half, point.y + half}};
        labels = {axisEdge, openEdge, openEdge, openEdge}; // labels[k]: what made the edge from polygon[k] to polygon[k + 1]
        for(const size_t &other : inPlane)
        {
            const PointT &otherPoint = del_.points_[other];
            const double nx = otherPoint.x - point.x, ny = otherPoint.y - point.y;
            const double mx = 0.5 * (otherPoint.x + point.x), my = 0.5 * (otherPoint.y + point.y);
            if(nx == 0 and ny == 0)
            {
                continue;
            }
            // Keep the side of the bisector closer to the cell's generator: (X - M) . (Q - P) <= 0
            clipped.clear();
            clippedLabels.clear();
            const size_t n = polygon.size();
            for(size_t k = 0; k < n; ++k)
            {
                const std::array<double, 2> &a = polygon[k], &b = polygon[(k + 1) % n];
                const double da = (a[0] - mx) * nx + (a[1] - my) * ny, db = (b[0] - mx) * nx + (b[1] - my) * ny;
                if(da <= 0)
                {
                    if(db > 0 and da < 0)
                    {
                        // Leaves through the bisector: the part up to the crossing keeps its label, then the bisector
                        const double s = da / (da - db);
                        clipped.push_back(a);
                        clippedLabels.push_back(labels[k]);
                        clipped.push_back({a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])});
                        clippedLabels.push_back(other);
                    }
                    else
                    {
                        clipped.push_back(a);
                        clippedLabels.push_back(db > 0 ? other : labels[k]);
                    }
                }
                else if(db < 0)
                {
                    // Enters through the bisector: from the crossing on, the edge keeps its label
                    const double s = da / (da - db);
                    clipped.push_back({a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])});
                    clippedLabels.push_back(labels[k]);
                }
            }
            polygon.swap(clipped);
            labels.swap(clippedLabels);
        }
        const size_t n = polygon.size();
        if(n < 3 or std::find(labels.begin(), labels.end(), openEdge) != labels.end())
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: the in-plane polygon of a cell is not closed");
            eo.addEntry("Cell", cell);
            eo.addEntry("Point", point);
            eo.addEntry("Polygon vertices", n);
            eo.addEntry("In-plane neighbors", inPlane.size());
            // What surrounds the cell: its in-plane neighbors, the vertices of its triangles (super-triangle corners and
            // labels past the point store are not neighbors) and the rectangle sides that survived the clipping
            eo.addEntry("Norg", Norg_);
            eo.addEntry("Point store size", del_.points_.size());
            for(const size_t &other : inPlane)
            {
                eo.addEntry("neighbor " + std::to_string(other), del_.points_[other]);
            }
            if(this->planeMesh_)
            {
                for(const size_t &triangleIdx : PointTetras_[cell])
                {
                    double cx = 0, cy = 0, radius = 0;
                    this->plane_.Circumcircle(triangleIdx, cx, cy, radius);
                    std::string vertices;
                    for(const size_t &vertex : this->plane_.Triangles()[triangleIdx].vertices)
                    {
                        vertices += (this->plane_.IsSuper(vertex) ? " super " : " ") + std::to_string(this->plane_.Label(vertex));
                    }
                    eo.addEntry("triangle " + std::to_string(triangleIdx) + " labels" + vertices + ", circumradius", radius);
                }
            }
            for(size_t k = 0; k < n; ++k)
            {
                eo.addEntry("polygon " + std::to_string(k) + (labels[k] == openEdge ? " (open side) x" : " x"), polygon[k][0]);
                eo.addEntry("polygon " + std::to_string(k) + " y", polygon[k][1]);
            }
            throw eo;
        }

        // Lifted vertices: polygon[k] onto wall f is face point first + 2 k + f
        const size_t first = tetra_centers_.size();
        for(size_t k = 0; k < n; ++k)
        {
            tetra_centers_.push_back(lift(0, polygon[k][0], polygon[k][1]));
            tetra_centers_.push_back(lift(1, polygon[k][0], polygon[k][1]));
        }
        for(size_t k = 0; k < n; ++k)
        {
            const size_t other = labels[k];
            if(other == axisEdge or (other < Norg_ and other < cell))
            {
                continue; // no face on the axis; a face with a lower local cell was built from that cell's polygon
            }
            const size_t next = (k + 1) % n;
            const PointT &otherPoint = del_.points_[other];
            if(std::hypot(polygon[next][0] - polygon[k][0], polygon[next][1] - polygon[k][1])
                < PLANE_FACE_EDGE_TOLERANCE * std::hypot(otherPoint.x - point.x, otherPoint.y - point.y))
            {
                ++this->planeFaceStats_.droppedEdges;
                continue;
            }
            ring.assign({first + 2 * k, first + 2 * next, first + 2 * next + 1, first + 2 * k + 1});
            if(not addFace(cell, other))
            {
                ++this->planeFaceStats_.droppedFaces;
            }
        }
        for(size_t f = 0; f < 2; ++f)
        {
            ring.clear();
            for(size_t k = 0; k < n; ++k)
            {
                ring.push_back(first + 2 * k + f);
            }
            if(not addFace(cell, mirrorIndices[f]))
            {
                MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a wall face vanished in the cleanup");
                eo.addEntry("Cell", cell);
                eo.addEntry("Point", point);
                eo.addEntry("Wall", f);
                eo.addEntry("Polygon vertices", n);
                throw eo;
            }
        }
    }
    this->planeFaceStats_.faces = faceCounter;
    this->FinishFaces(faceCounter);
}

template <typename PointT>
inline double Voronoi3D<PointT>::GetRadius(const size_t &index) const
{
    if(this->planeMesh_)
    {
        double cx, cy, radius;
        this->plane_.Circumcircle(index, cx, cy, radius);
        return radius;
    }
    if(R_[index] < 0 || !del_.IsTetraCenterValid(index))
    {
        R_[index] = CalcTetraRadiusCenter(index);
        const_cast<Delaunay3D<PointT> &>(del_).MarkTetraCenterValid(index);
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
double Voronoi3D<PointT>::CalcTetraRadiusCenter(const size_t &index) const
{
    PointT v2(del_.points_[del_.tetras_[index].points[1]]);
    v2 -= del_.points_[del_.tetras_[index].points[0]];
    PointT v3(del_.points_[del_.tetras_[index].points[2]]);
    v3 -= del_.points_[del_.tetras_[index].points[0]];
    PointT v4(del_.points_[del_.tetras_[index].points[3]]);
    v4 -= del_.points_[del_.tetras_[index].points[0]];

    auto det3 = [](double a00, double a01, double a02,
                    double a10, double a11, double a12,
                    double a20, double a21, double a22) {
        return a00*(a11*a22 - a12*a21) + a01*(a12*a20 - a10*a22) + a02*(a10*a21 - a11*a20);
    };

    double a = det3(v2.x, v2.y, v2.z, v3.x, v3.y, v3.z, v4.x, v4.y, v4.z);
    if(std::abs(a) < 100 * std::numeric_limits<double>::min())
        return CalcTetraRadiusCenterHiPrecision(index);

    double s2 = ScalarProd(v2, v2), s3 = ScalarProd(v3, v3), s4 = ScalarProd(v4, v4);
    double DDx =  det3(s2, v2.y, v2.z, s3, v3.y, v3.z, s4, v4.y, v4.z);
    double DDy = -det3(s2, v2.x, v2.z, s3, v3.x, v3.z, s4, v4.x, v4.z);
    double DDz =  det3(s2, v2.x, v2.y, s3, v3.x, v3.y, s4, v4.x, v4.y);
    PointT center = PointT(DDx / (2 * a), DDy / (2 * a), DDz / (2 * a)) + del_.points_[del_.tetras_[index].points[0]];
    tetra_centers_[index] = center;
    double Rres = 0.5 * std::sqrt(DDx * DDx + DDy * DDy + DDz * DDz) / std::abs(a);
    // Sanity check
    /*double Rcheck0 = fastabs(del_.points_[del_.tetras_[index].points[0]] - center);
        double Rcheck1 = fastabs(del_.points_[del_.tetras_[index].points[1]] - center);
        double Rcheck2 = fastabs(del_.points_[del_.tetras_[index].points[2]] - center);
        double Rcheck3 = fastabs(del_.points_[del_.tetras_[index].points[3]] - center);*/
    PointT v1(del_.points_[del_.tetras_[index].points[0]]);
    double Rcheck0 = fastabs(v1 - center);
    v2 += v1;
    v2 -= center;
    double Rcheck1 = fastabs(v2);
    v3 += v1;
    v3 -= center;
    double Rcheck2 = fastabs(v3);
    v4 += v1;
    v4 -= center;
    double Rcheck3 = fastabs(v4);
    double tol = 1 + 1e-6;
    if (((Rcheck0 + Rcheck1 + Rcheck2 + Rcheck3) * tol < (4 * Rcheck0)) || ((Rcheck0 + Rcheck1 + Rcheck2 + Rcheck3) > (tol * 4 * Rcheck0)))
        return CalcTetraRadiusCenterHiPrecision(index);
    if (Rcheck0 > tol * Rres || Rcheck0 * tol < Rres)
        return CalcTetraRadiusCenterHiPrecision(index);
    double const a_tol = 1e-8;
    if (std::abs(a) < Rres * Rres * Rres * a_tol)
        return CalcTetraRadiusCenterHiPrecision(index);
    return Rres;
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

template <typename PointT>
void Voronoi3D<PointT>::GetTetraCM(std::array<PointT, 4> const &points, PointT &CM) const
{
    double x = 0, y = 0, z = 0;
    //CM.Set(0, 0, 0);
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd reduction(+ \
                                                     : x, y, z)
#endif
    for (std::size_t i = 0; i < 4; i++)
    {
        x += points[i].x;
        y += points[i].y;
        z += points[i].z;
    }
    CM = PointT(x, y, z);
    CM *= 0.25;
}

template <typename PointT>
double Voronoi3D<PointT>::GetTetraVolume(std::array<PointT, 4> const &points) const
{
    return std::abs(orient3d(points)) / 6.0;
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
void Voronoi3D<PointT>::EnsureMyPointsTree() const
{
    if(this->myPointsTree != nullptr || !this->myPointsTreeLazyPending_)
    {
        return;
    }
    PointT TreeLL = this->ll_;
    PointT TreeUR = this->ur_;
    if(this->myPointsTreeExpandedBounds_)
    {
        const PointT Width = this->ur_ - this->ll_;
        TreeLL = this->ll_ - Width * 0.00001;
        TreeUR = this->ur_ + Width * 0.00001;
    }
    this->myPointsTree = std::make_shared<OctTree<IVec>>(
        IVec(TreeLL, std::numeric_limits<size_t>::max()),
        IVec(TreeUR, std::numeric_limits<size_t>::max()));
    if(this->del_.points_.size() >= this->Norg_)
    {
        for(size_t pointIdx = 0; pointIdx < this->Norg_; ++pointIdx)
        {
            const PointT &point = this->del_.points_[pointIdx];
            this->myPointsTree->insert(IVec(point.x, point.y, point.z, pointIdx));
        }
    }
    else
    {
        for(size_t pointIdx = 0; pointIdx < this->Norg_; ++pointIdx)
        {
            const PointT &point = this->allMyPoints[this->indicesInAllMyPoints.at(pointIdx)];
            this->myPointsTree->insert(IVec(point.x, point.y, point.z, pointIdx));
        }
    }
    this->myPointsTreeLazyPending_ = false;
}

template <typename PointT>
size_t Voronoi3D<PointT>::GetContainingCell(const PointT &point) const
{
    this->EnsureMyPointsTree();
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
    const int minSx = this->periodic_[0] ? -1 : 0;
    const int maxSx = this->periodic_[0] ? 1 : 0;
    const int minSy = this->periodic_[1] ? -1 : 0;
    const int maxSy = this->periodic_[1] ? 1 : 0;
    const int minSz = this->periodic_[2] ? -1 : 0;
    const int maxSz = this->periodic_[2] ? 1 : 0;
    for(int sx = minSx; sx <= maxSx; ++sx)
    {
        for(int sy = minSy; sy <= maxSy; ++sy)
        {
            for(int sz = minSz; sz <= maxSz; ++sz)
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
    return this->indicesInInputPoints;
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
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd
#endif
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
                                                periodicImagePhysical_(other.periodicImagePhysical_),
                                                hasGeneratorPlane_(other.hasGeneratorPlane_), generatorPlaneNormal_(other.generatorPlaneNormal_),
                                                generatorPlaneOffset_(other.generatorPlaneOffset_), alwaysMirroredFaces_(other.alwaysMirroredFaces_),
                                                alwaysMirroredInDelaunay_(other.alwaysMirroredInDelaunay_), planeFaces_(other.planeFaces_),
                                                planeFaceStats_(other.planeFaceStats_), planeMesh_(other.planeMesh_), plane_(other.plane_),
                                                myPointsTree(other.myPointsTree),
                                                flatAllMyPointsTree_(other.flatAllMyPointsTree_),
                                                myPointsTreeLazyPending_(other.myPointsTreeLazyPending_),
                                                myPointsTreeExpandedBounds_(other.myPointsTreeExpandedBounds_),
                                                #ifdef MADVORO_WITH_MPI
                                                    pointsManager(other.pointsManager ? other.pointsManager->clone() : nullptr), indexingToSave(other.indexingToSave),
                                                #endif // MADVORO_WITH_MPI
                                                rangeFinder(other.rangeFinder), allMyPoints(other.allMyPoints),
                                                allPointsWeights(other.allPointsWeights), radiuses(other.radiuses),
                                                indicesInAllMyPoints(other.indicesInAllMyPoints),
                                                indicesInInputPoints(other.indicesInInputPoints),
                                                allMyPointInputIndices(other.allMyPointInputIndices)
                                                {
                                                    // A copy keeps the trace level; its record starts empty.
                                                    this->PartialBuildTraceLevel_ = other.PartialBuildTraceLevel_;
                                                }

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
void Voronoi3D<PointT>::SyncPartialBuildData(std::vector<T> &partialBuildData, std::vector<T> &allBuildData,
                                             double *BarrierWaitSeconds) const
{
  (void)BarrierWaitSeconds; // used only by the MPI exchange below
  size_t Norg = this->GetPointNo();
  if(partialBuildData.size() < Norg)
  {
    MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::SyncPartialBuildData: Partial build data has lower size than the number of points");
    eo.addEntry("Partial build data size", partialBuildData.size());
    eo.addEntry("Number of points", Norg);
    throw eo;
  }
    // allBuildData is stored in compact allMyPoints order here.  The public
    // GetIndicesInAllPoints() map instead targets the original Build* input.
    const AllPointsMap &indicesInAllMyPoints = this->indicesInAllMyPoints;
  if(indicesInAllMyPoints.size() < Norg)
  {
    MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::SyncPartialBuildData: local-to-global map is incomplete");
    eo.addEntry("Map size", indicesInAllMyPoints.size());
    eo.addEntry("Number of points", Norg);
    throw eo;
  }

  allBuildData.resize(this->GetAllPointsNo());

  for(size_t i = 0; i < Norg; i++)
  {
      auto const map_it = indicesInAllMyPoints.find(i);
      if(map_it == indicesInAllMyPoints.end() || map_it->second >= allBuildData.size())
      {
        MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::SyncPartialBuildData: invalid local-to-global map entry");
        eo.addEntry("Local index", i);
        throw eo;
      }
      size_t pointIdx = map_it->second;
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
          if(pointIdx >= allBuildData.size())
          {
            MadVoro::Exception::MadVoroException eo("Voronoi3D<PointT>::SyncPartialBuildData: mapped index exceeds all data");
            eo.addEntry("Local index", i);
            eo.addEntry("Mapped index", pointIdx);
            throw eo;
          }
          partialBuildData[i] = allBuildData[pointIdx];
      }
  }

  #ifdef MADVORO_WITH_MPI
      // GetDuplicatedPoints() is indexed in compact allMyPoints space, as is
      // allBuildData.  partialBuildData is instead indexed by Delaunay point.
      std::vector<std::vector<T>> incoming = MPI_exchange_data_indexed(
          this->GetDuplicatedProcs(), allBuildData,
          this->GetDuplicatedPoints(), 1, BarrierWaitSeconds);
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
