/*! \file ClipExecutor.hpp
  \brief Runs the cell clipping kernels as VOLT stages: clipping the cells ("madvoro.build.clipping"), then their
  vertices and raw faces ("madvoro.geometry.faces"). The loops decide in floating point and double-double; the cells
  they cannot decide are clipped again in expansions, and those still undecided exactly on the host. Likewise a vertex
  floating point cannot place is placed on the host, and so are the raw faces of a cell too large for the loops' scratch.
*/
#ifndef MADVORO_GEOMETRY_CLIP_EXECUTOR_HPP
#define MADVORO_GEOMETRY_CLIP_EXECUTOR_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "VOLT/Host.hpp"
#include "FlatMesh.hpp"
#include "RawFaces.hpp"
#include "kernels/ClipCell.hpp"
#include "kernels/ClipFaces.hpp"

namespace MadVoro
{
namespace Geometry
{

//! \brief Points sorted into a uniform grid of about two points per grid cell
struct ClipGrid
{
    VOLT::vector<flat_index_t> cellStart;
    VOLT::vector<flat_index_t> points;
    FlatPoint low{0.0, 0.0, 0.0};
    double size = 1;
    int dims[3] = {0, 0, 0};
};

//! \brief The grid of points [first, last) of `points`, but those `skip` marks (no grid cells if there are none)
ClipGrid MakeClipGrid(const VOLT::vector<FlatPoint> &points, flat_index_t first, flat_index_t last, const std::vector<std::uint8_t> &skip);

//! \brief What failed in a Finish, and in which cell
struct ClipFinishReport
{
    ClipFinishError error = ClipFinishError::None;
    flat_index_t cell = FLAT_INVALID_INDEX;
};

//! \brief The cells' arrays, CLIP_MAX_PLANES planes and CLIP_MAX_VERTICES vertices per cell
struct ClipCellArrays
{
    VOLT::vector<flat_index_t> planes;
    VOLT::vector<std::uint8_t> planeCount;
    VOLT::vector<ClipTriangle> triangles;
    VOLT::vector<FlatPoint> vertices;
    VOLT::vector<std::uint8_t> triangleCount;
    VOLT::vector<double> radius2, known;
    VOLT::vector<ClipStatus> status;

    //! \brief Room for `cellCount` cells, each to be written before it is read
    void Resize(flat_index_t cellCount);
};

//! \brief Calls of a build: Reset, then Update after points are added, then Finish
class ClipExecutor
{
public:
    //! \brief Every cell is the cube clipped by the walls; `points` (the cells', then the ghosts') must outlive the calls
    void Reset(const VOLT::vector<FlatPoint> &points, flat_index_t cellCount, const FlatPoint &cubeLow, const FlatPoint &cubeHigh, const ClipWalls &walls);

    //! \brief Clips the cells by the points they may not have been clipped by (`added`: the grid of the points from `firstNew` on, or null)
    void Update(const ClipGrid &all, const ClipGrid *added, flat_index_t firstNew);

    //! \brief Each cell's vertex count, and the squared distance from its point to its farthest vertex
    void Radii(std::vector<std::uint8_t> &vertexCounts, std::vector<double> &radius2) const;

    //! \brief The vertices (not relative to the points) of cellList[k], from offsets[k]
    void Vertices(const std::vector<flat_index_t> &cellList, const std::vector<flat_index_t> &offsets, std::vector<FlatPoint> &positions);

    /*! \brief The vertices and raw faces of the cells, the cells' faces in `order` (valid until the next Reset or
        Finish); mirrorOf[cell * walls + wall]: the cell's mirror ghost across the wall */
    ClipFinishReport Finish(const std::vector<flat_index_t> &order, const VOLT::vector<flat_index_t> &mirrorOf, RawFaces &raw);

    //! \brief The cells the last update clipped exactly on the host, and of them those with a vertex floating point could not place
    std::size_t Resolved(void) const
    {
        return this->resolved_;
    }

    std::size_t ResolvedForVertices(void) const
    {
        return this->resolvedVertex_;
    }

    //! \brief The cells the last update clipped again in expansions
    std::size_t ResolvedWithExpansions(void) const
    {
        return this->resolvedWithExpansions_;
    }

    void Release(void)
    {
        *this = ClipExecutor();
    }

private:
    //! \brief The cells' view from each array's elements, by `elements` (where a stage runs, or on the host); the
    //! vertices relative to the points (the largest array) only `withVertices`
    template<typename Elements>
    ClipCellsView CellsView(const Elements &elements, bool withVertices = true)
    {
        ClipCellsView view;
        view.points = elements(*this->points_);
        view.cellCount = this->cellCount_;
        view.cubeLow = this->cubeLow_;
        view.cubeHigh = this->cubeHigh_;
        view.walls = this->walls_;
        view.planes = elements(this->cells_.planes);
        view.planeCount = elements(this->cells_.planeCount);
        view.triangles = elements(this->cells_.triangles);
        view.vertices = withVertices ? elements(this->cells_.vertices) : nullptr;
        view.triangleCount = elements(this->cells_.triangleCount);
        view.radius2 = elements(this->cells_.radius2);
        view.known = elements(this->cells_.known);
        view.status = elements(this->cells_.status);
        return view;
    }

    // the cells floating point (or expansions) could not decide
    std::vector<flat_index_t> Undecided(void) const;

    // clips exactly, on the host, the cells expansions could not decide
    void ResolveOnHost(const ClipGrid &all, const std::vector<flat_index_t> &cells);

    const VOLT::vector<FlatPoint> *points_ = nullptr;
    flat_index_t cellCount_ = 0;
    FlatPoint cubeLow_{0.0, 0.0, 0.0}, cubeHigh_{0.0, 0.0, 0.0};
    ClipWalls walls_;
    ClipCellArrays cells_;
    std::size_t resolved_ = 0, resolvedVertex_ = 0, resolvedWithExpansions_ = 0;
    // the tessellation
    VOLT::vector<FlatPoint> tessellationVertices_;
    RawFaceArrays raw_;
};

} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_CLIP_EXECUTOR_HPP
