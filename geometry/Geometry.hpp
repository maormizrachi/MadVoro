/*! \file Geometry.hpp
  \brief The geometry the Delaunay builder takes from its flat mesh: circumcenters and raw faces (the shared face
  stage, FaceStage.hpp, finishes them). Each is a VOLT loop of its feature ("madvoro.geometry.circumcenters",
  "madvoro.geometry.faces"), so it runs serially, on the host's threads or on a device as configured (a loop started
  inside a thread subdomain's loop runs serially on its thread).

  Work a loop cannot finish is done on the host: circumcenters that need extended precision (by the builder), and the
  raw faces of a point whose rings do not fit the loop's fixed scratch (the same kernel, with a scratch sized for it).
*/
#ifndef MADVORO_GEOMETRY_GEOMETRY_HPP
#define MADVORO_GEOMETRY_GEOMETRY_HPP

#include <cstdint>
#include <vector>

#include "VOLT/Host.hpp"
#include "FlatMesh.hpp"
#include "FlatVoronoi.hpp"
#include "RawFaces.hpp"
#include "kernels/FaceBuild.hpp"

namespace MadVoro
{
namespace Geometry
{
//! \brief A face-building failure, at the earliest point (in build order) where it occurred.
struct FaceBuildReport
{
    FaceBuildResult result;
    flat_index_t point = FLAT_INVALID_INDEX;
};

/*! \brief Circumcenters of the tetrahedra with compute[t] != 0, into out.vertices, out.tetraRadius and
    out.tetraStatus. The other tetrahedra keep their vertices. */
void ComputeCircumcenters(const FlatMesh &mesh, const VOLT::vector<std::uint8_t> &compute, FlatVoronoi &out);

/*! \brief The raw faces of the mesh's owned points into `raw`, each point's faces together and the points in `order`.
    Two passes: the first counts each point's faces and face vertices, a prefix sum gives where each point writes, and
    the second writes them.
    \return The failure at the earliest point in `order`, if any (nothing is filled then). */
FaceBuildReport BuildRawFaces(const FlatMesh &mesh, const std::vector<flat_index_t> &order, RawFaceArrays &raw);
} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_GEOMETRY_HPP
