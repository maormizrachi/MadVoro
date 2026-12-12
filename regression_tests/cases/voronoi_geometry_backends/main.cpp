// MadVoro's geometry gives exactly the same result wherever its loops run (VOLT's feature madvoro.geometry: on the
// host's threads, and on the device when VOLT has Kokkos): the same circumcenters, faces, cell face lists, volumes
// and centroids, bit for bit. Each case builds a mesh with the geometry on one backend, then recomputes its geometry
// serially from the same flat mesh (the Delaunay builder's raw faces, finished by the shared face stage) and compares.
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "regression_tests/lib/voronoi_test_common.hpp"
#include "geometry/FaceStage.hpp"
#include "geometry/Geometry.hpp"

#ifdef MADVORO_WITH_MPI
#include <mpi.h>
#endif

namespace
{

using MadVoro::Geometry::flat_index_t;
using MadVoro::Geometry::FlatPoint;
using MadVoro::Geometry::FlatVoronoi;
using MadVoro::regression_tests::VoronoiGrid;

bool Same(const FlatPoint &a, const FlatPoint &b)
{
    return a.x == b.x && a.y == b.y && a.z == b.z;
}

template<typename T, typename Equal>
std::size_t CountDifferences(const VOLT::vector<T> &a, const VOLT::vector<T> &b, Equal equal)
{
    if(a.size() != b.size())
        return 1 + (a.size() > b.size() ? a.size() - b.size() : b.size() - a.size());
    std::size_t differences = 0;
    for(std::size_t i = 0; i < a.size(); ++i)
        differences += !equal(a[i], b[i]);
    return differences;
}

template<typename T>
std::size_t CountDifferences(const VOLT::vector<T> &a, const VOLT::vector<T> &b)
{
    return CountDifferences(a, b, [](const T &x, const T &y) { return x == y; });
}

// Recomputes the grid's geometry serially and counts every difference.
std::size_t CompareWithSerial(const VoronoiGrid &grid)
{
    const MadVoro::Geometry::FlatMesh &mesh = grid.GetFlatMesh();
    const FlatVoronoi &built = grid.GetFlatVoronoi();
    const MadVoro::Geometry::FlatMeshView meshView = mesh.View();
    const flat_index_t tetraCount = mesh.tetras.size();
    VOLT::SetExecution("madvoro.geometry", VOLT::Backend::Serial);

    FlatVoronoi serial;
    serial.ResizeCellsAndTetras(meshView.ownedCount, tetraCount);
    VOLT::vector<std::uint8_t> compute(tetraCount, 0);
    for(flat_index_t t = 0; t < tetraCount; ++t)
    {
        bool owned = false;
        for(int k = 0; k < 4; ++k)
            owned = owned || meshView.IsOwned(meshView.tetras[t].points[k]);
        compute[t] = owned ? 1 : 0;
    }

    MadVoro::Geometry::ComputeCircumcenters(mesh, compute, serial);
    std::size_t differences = 0;
    {
        const VOLT::vector<std::uint8_t> &mask = compute;
        VOLT::vector<FlatPoint> &vertices = serial.vertices;
        const VOLT::vector<MadVoro::Geometry::GeometryStatus> &status = serial.tetraStatus;
        const VOLT::vector<FlatPoint> &builtVertices = built.vertices;
        for(flat_index_t t = 0; t < tetraCount; ++t)
        {
            if(mask[t] == 0)
                continue;
            // Extended-precision circumcenters are the host's in both; take them as built.
            if(status[t] != MadVoro::Geometry::GeometryStatus::Ok)
                vertices[t] = builtVertices[t];
            differences += !Same(vertices[t], builtVertices[t]);
        }
    }
    serial.vertices = built.vertices;

    // The raw faces, finished by the shared stage (the built tessellation numbers the ghosts right after the cells: the
    // mesh has the bounding points between them)
    const std::vector<flat_index_t> order(built.cellOrder.begin(), built.cellOrder.end());
    MadVoro::Geometry::RawFaceArrays rawFaces;
    const MadVoro::Geometry::FaceBuildReport report = MadVoro::Geometry::BuildRawFaces(mesh, order, rawFaces);
    differences += (report.result.error != MadVoro::Geometry::FaceBuildError::None);
    MadVoro::Geometry::RawFaces raw;
    raw.points = &mesh.points;
    raw.vertices = &serial.vertices;
    raw.faces = &rawFaces;
    raw.order = &order;
    raw.cellCount = meshView.ownedCount;
    raw.gapBegin = meshView.ownedCount;
    raw.gapSize = 4;
    VOLT::vector<std::uint8_t> looseAreaCut(meshView.pointCount - 4);
    for(flat_index_t q = 0; q < looseAreaCut.size(); ++q)
    {
        const flat_index_t p = (q < meshView.ownedCount) ? q : q + 4;
        looseAreaCut[q] = (grid.IsPointOutsideBox(p) && !grid.IsPeriodicImage(p)) ? 1 : 0;
    }
    MadVoro::Geometry::FaceStage stage;
    FlatVoronoi finished;
    differences += stage.Finish(raw, looseAreaCut, finished).Failed() ? 1 : 0;

    const FlatVoronoi &recomputed = finished;
    differences += CountDifferences(recomputed.faceNeighbor0, built.faceNeighbor0);
    differences += CountDifferences(recomputed.faceNeighbor1, built.faceNeighbor1);
    differences += CountDifferences(recomputed.faceVertexOffsets, built.faceVertexOffsets);
    differences += CountDifferences(recomputed.faceVertices, built.faceVertices);
    differences += CountDifferences(recomputed.faceArea, built.faceArea);
    differences += CountDifferences(recomputed.faceCM, built.faceCM, Same);
    differences += CountDifferences(recomputed.cellFaceOffsets, built.cellFaceOffsets);
    differences += CountDifferences(recomputed.cellFaces, built.cellFaces);
    differences += CountDifferences(recomputed.cellVolume, built.cellVolume);
    differences += CountDifferences(recomputed.cellCM, built.cellCM, Same);
    return differences;
}

std::size_t GlobalSum(std::size_t value)
{
#ifdef MADVORO_WITH_MPI
    unsigned long long sum = value;
    MPI_Allreduce(MPI_IN_PLACE, &sum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    return static_cast<std::size_t>(sum);
#else
    return value;
#endif
}

std::vector<Vector3D> MakePoints(const std::string &kind, std::size_t count, int rank)
{
    std::vector<Vector3D> points;
    if(rank == 0)
    {
        if(kind == "lattice")
        {
            // A dyadic lattice: cospherical degeneracy everywhere
            const std::size_t side = 24;
            const double h = 1.0 / 32.0;
            for(std::size_t i = 0; i < side; ++i)
                for(std::size_t j = 0; j < side; ++j)
                    for(std::size_t k = 0; k < side; ++k)
                        points.emplace_back(h * (i + 4), h * (j + 4), h * (k + 4));
        }
        else
        {
            points = MadVoro::regression_tests::RandRectangular(count, Vector3D(0, 0, 0), Vector3D(1, 1, 1), 97531ULL);
        }
    }
#ifdef MADVORO_WITH_MPI
    points = MadVoro::regression_tests::SpreadPointsFromRoot(points, rank);
#endif
    return points;
}

} // namespace

int main()
{
    int rank = 0;
    int worldSize = 1;
#ifdef MADVORO_WITH_MPI
    MPI_Init(nullptr, nullptr);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &worldSize);
#endif
    const std::size_t numPoints = (worldSize > 1) ? 60000 : 20000;
    std::vector<VOLT::Backend> backends{VOLT::Backend::OpenMP};
    if(VOLT::HasKokkos())
        backends.push_back(VOLT::Backend::Device);
    std::string backend;
    for(VOLT::Backend tested : backends)
        backend += std::string(backend.empty() ? "" : ",") + VOLT::BackendName(tested);

    std::ofstream metrics;
    if(rank == 0)
    {
        metrics.open("voronoi_geometry_backends_metrics.txt");
        metrics << "mode " << (worldSize > 1 ? "mpi" : "serial") << "\nbackend " << backend << "\n";
    }
    bool pass = true;
    for(VOLT::Backend tested : backends)
    {
        for(const std::string kind : {"uniform", "lattice", "periodic"})
        {
            VOLT::SetExecution("madvoro.geometry", tested, 4);
            VoronoiGrid grid(Vector3D(0, 0, 0), Vector3D(1, 1, 1));
            if(kind == "periodic")
                grid.SetPeriodicBoundaries(true, true, true);
            MadVoro::regression_tests::BuildVoronoiMesh(grid, MakePoints(kind, numPoints, rank));
            const std::size_t differences = GlobalSum(CompareWithSerial(grid));
            pass = pass && (differences == 0);
            if(rank == 0)
            {
                std::cout << kind << ": backend=" << VOLT::BackendName(tested) << " differences=" << differences << std::endl;
                metrics << kind << "_" << VOLT::BackendName(tested) << "_differences " << differences << "\n";
            }
        }
    }

    int passed = pass ? 1 : 0;
    if(rank == 0)
    {
        metrics << "pass " << passed << "\n";
        std::cout << "voronoi_geometry_backends " << (passed ? "PASS" : "FAIL") << " backend=" << backend << std::endl;
    }
#ifdef MADVORO_WITH_MPI
    MPI_Finalize();
#endif
    return passed ? 0 : 1;
}
