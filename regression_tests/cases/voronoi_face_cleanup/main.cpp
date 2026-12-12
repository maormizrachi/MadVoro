// Faces must keep at least three vertices after the collinear-vertex cleanup:
// - CleanSameLine on near-collinear faces (a recorded one, then random ones) either
//   drops the face or leaves three vertices or more. It used to keep a face it had
//   cut to two vertices when the last vertex erased was the second to last one.
//   In RICH's Rayleigh-Taylor test (1M cells, one rank) such a face was a sliver
//   between a wall cell and its neighbor's mirror, so the mirror had two boundary
//   faces and the rigid-wall ghosts failed ("bad insert in rigidghost").
// - A Cartesian grid jittered by 1e-10 built in a box: every face has three vertices
//   or more, and every wall ghost is on exactly one boundary face. Grids this small
//   did not hit the bug before the fix (it is rare per face); this checks the
//   invariant the rigid walls need, the faces above check the cleanup itself.
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <vector>

#include "regression_tests/lib/voronoi_test_common.hpp"
#include "geometry/kernels/FaceBuild.hpp"

#ifdef MADVORO_WITH_MPI
#include <mpi.h>
#endif

namespace
{

using MadVoro::Geometry::flat_index_t;
using MadVoro::Geometry::FlatPoint;

// Returns 1 if CleanSameLine keeps the face with fewer than three vertices.
int KeepsShortFace(const std::vector<FlatPoint> &centers)
{
    const flat_index_t N = centers.size();
    std::vector<flat_index_t> face(N), old(N);
    std::vector<double> areas(N);
    for(flat_index_t i = 0; i < N; ++i)
        face[i] = i;
    flat_index_t size = N;
    const bool kept = MadVoro::Geometry::face_detail::CleanSameLine(face.data(), size, centers.data(), areas.data(),
                                                                     old.data());
    return (kept && size < 3) ? 1 : 0;
}

// Near-collinear faces: two clusters of vertices on a segment, jittered
std::size_t CheckCleanSameLine(void)
{
    // Kept as a two-vertex face before the fix
    std::size_t errors = KeepsShortFace({FlatPoint{0x1.ffffed51b3f38p-1, 0x1.fffff51578d19p-2, 0x1.63d701d80c797p+0},
                                         FlatPoint{0x1.00000a2cc7b97p+0, 0x1.066664b1ecc69p-1, 0x1.63d702853c426p+0},
                                         FlatPoint{0x1.0000085ad084ep+0, 0x1.06666396fc3a8p-1, 0x1.63d703bc98a28p+0},
                                         FlatPoint{0x1.ffffe60a619e5p-1, 0x1.06664cdaf009bp-1, 0x1.63d6fbc83331ep+0}});
    std::mt19937_64 gen(1);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const double jitters[] = {1e-6, 1e-8, 1e-10, 1e-12, 1e-14};
    for(std::size_t trial = 0; trial < 1000000; ++trial)
    {
        const std::size_t N = 3 + trial % 4;
        const double eps = jitters[(trial / 4) % 5];
        std::vector<FlatPoint> centers(N);
        for(FlatPoint &c : centers)
        {
            const double t = u(gen) > 0 ? 0.0 : 1.0;
            c = FlatPoint{1.0 + eps * u(gen), 0.5 + 0.0125 * t + eps * u(gen), 1.39 + eps * u(gen)};
        }
        errors += KeepsShortFace(centers);
    }
    return errors;
}

// Returns {faces with fewer than three vertices, wall ghosts on more than one boundary face}
std::pair<std::size_t, std::size_t> CheckJitteredGrid(void)
{
    const Vector3D ll(0, 0, 0), ur(1, 1, 2);
    const std::size_t nx = 24, ny = 24, nz = 48;
    std::mt19937_64 gen(7);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<Vector3D> points;
    points.reserve(nx * ny * nz);
    for(std::size_t i = 0; i < nx; ++i)
        for(std::size_t j = 0; j < ny; ++j)
            for(std::size_t k = 0; k < nz; ++k)
                points.push_back(Vector3D((i + 0.5) / nx + 1e-10 * u(gen), (j + 0.5) / ny + 1e-10 * u(gen),
                                          2 * (k + 0.5) / nz + 1e-10 * u(gen)));
    MadVoro::regression_tests::VoronoiGrid grid(ll, ur);
    MadVoro::regression_tests::BuildVoronoiMesh(grid, points);

    std::size_t shortFaces = 0;
    std::map<std::size_t, std::size_t> ghostFaces;
    const std::size_t Norg = grid.GetPointNo();
    for(std::size_t f = 0; f < grid.GetTotalFacesNumber(); ++f)
    {
        shortFaces += grid.GetPointsInFace(f).size() < 3;
        if(grid.BoundaryFace(f))
        {
            const std::pair<std::size_t, std::size_t> &n = grid.GetFaceNeighbors(f);
            ++ghostFaces[n.first >= Norg ? n.first : n.second];
        }
    }
    std::size_t sharedGhosts = 0;
    for(const std::pair<const std::size_t, std::size_t> &g : ghostFaces)
        sharedGhosts += g.second > 1;
    return {shortFaces, sharedGhosts};
}

} // namespace

int main()
{
    int rank = 0;
#ifdef MADVORO_WITH_MPI
    MPI_Init(nullptr, nullptr);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    const std::size_t cleanupErrors = CheckCleanSameLine();
    const auto [shortFaces, sharedGhosts] = CheckJitteredGrid();
    const int passed = (cleanupErrors == 0 && shortFaces == 0 && sharedGhosts == 0) ? 1 : 0;

    if(rank == 0)
    {
        std::cout << "voronoi_face_cleanup\n"
                  << "clean_same_line_short_faces = " << cleanupErrors << "\n"
                  << "grid_short_faces            = " << shortFaces << "\n"
                  << "grid_shared_wall_ghosts     = " << sharedGhosts << "\n"
                  << "pass                        = " << passed << std::endl;
        std::ofstream out("voronoi_face_cleanup_metrics.txt");
        out << "clean_same_line_short_faces " << cleanupErrors << "\n"
            << "grid_short_faces " << shortFaces << "\n"
            << "grid_shared_wall_ghosts " << sharedGhosts << "\n"
            << "pass " << passed << "\n";
    }

#ifdef MADVORO_WITH_MPI
    MPI_Finalize();
#endif
    return passed ? 0 : 1;
}
