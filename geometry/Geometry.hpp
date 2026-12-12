/*! \file Geometry.hpp
  \brief The geometry of a Voronoi build from its flat Delaunay mesh: circumcenters, faces, and cell volumes and
  centroids. Each step is a VOLT loop of its own feature ("madvoro.geometry.circumcenters", ".faces", ".moments"), so
  it runs serially, on the host's threads or on a device as configured (a loop started inside a thread subdomain's
  loop runs serially on its thread).

  The calls of one build are, in order: ComputeCircumcenters, ComputeFaces, ComputeCellMoments. Work a loop cannot
  finish is done on the host: circumcenters that need extended precision (by Voronoi3D), cell volumes that need the
  exact orient3d, and the faces of a point whose rings do not fit the loop's fixed scratch (the same kernel, with a
  scratch sized for the point).
*/
#ifndef MADVORO_GEOMETRY_GEOMETRY_HPP
#define MADVORO_GEOMETRY_GEOMETRY_HPP

#include <cstdint>

#include "VOLT/Host.hpp"
#include "FlatMesh.hpp"
#include "FlatVoronoi.hpp"
#include "kernels/Circumcenter.hpp"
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

/*! \brief Builds every face of the owned points into `out`, whose vertices must hold the circumcenters. Points are
    processed in `order`, in two passes: the first counts each point's faces and face vertices, a prefix sum gives
    where each point writes, and the second writes them. Faces are therefore numbered as if built one point after the
    other in `order`, and each cell lists its faces in increasing face order.
    \return The failure at the earliest point in `order`, if any (nothing is filled then). */
FaceBuildReport ComputeFaces(const FlatMesh &mesh, const VOLT::vector<flat_index_t> &order,
                             const VOLT::vector<std::uint8_t> &looseAreaCut, FlatVoronoi &out);

/*! \brief Volume and centroid of every owned cell into out.cellVolume and out.cellCM. Cells whose volumes the static
    filter could not certify are recomputed on the host with the exact orient3d. */
void ComputeCellMoments(const FlatMesh &mesh, FlatVoronoi &out);
} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_GEOMETRY_HPP
