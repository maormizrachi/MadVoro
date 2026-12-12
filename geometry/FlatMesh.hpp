#ifndef MADVORO_GEOMETRY_FLAT_MESH_HPP
#define MADVORO_GEOMETRY_FLAT_MESH_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#include "VOLT/Macros.hpp"
#include "VOLT/Vector.hpp"

namespace MadVoro
{
namespace Geometry
{

// Matches the Delaunay's own indices; FLAT_INVALID_INDEX marks removed tetrahedra there too.
using flat_index_t = std::size_t;
constexpr flat_index_t FLAT_INVALID_INDEX = std::numeric_limits<flat_index_t>::max();

struct FlatPoint
{
    double x;
    double y;
    double z;
};

VOLT_INLINE_FUNCTION FlatPoint operator+(const FlatPoint &a, const FlatPoint &b)
{
    return FlatPoint{a.x + b.x, a.y + b.y, a.z + b.z};
}

VOLT_INLINE_FUNCTION FlatPoint operator-(const FlatPoint &a, const FlatPoint &b)
{
    return FlatPoint{a.x - b.x, a.y - b.y, a.z - b.z};
}

VOLT_INLINE_FUNCTION FlatPoint operator*(double s, const FlatPoint &a)
{
    return FlatPoint{s * a.x, s * a.y, s * a.z};
}

VOLT_INLINE_FUNCTION double Dot(const FlatPoint &a, const FlatPoint &b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

VOLT_INLINE_FUNCTION FlatPoint Cross(const FlatPoint &a, const FlatPoint &b)
{
    return FlatPoint{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

template<typename PointT>
inline FlatPoint ToFlatPoint(const PointT &point)
{
    return FlatPoint{point.x, point.y, point.z};
}

//! \brief A removed tetrahedron has every entry FLAT_INVALID_INDEX.
struct FlatTetra
{
    flat_index_t points[4];
    flat_index_t neighbors[4];
};

static_assert(std::is_trivially_copyable<FlatPoint>::value, "FlatPoint must be trivially copyable");
static_assert(std::is_trivially_copyable<FlatTetra>::value, "FlatTetra must be trivially copyable");

//! \brief Points [0, ownedCount) are owned; point-to-tetrahedra lists (CSR) exist for those only.
struct FlatMeshView
{
    const FlatPoint *points = nullptr;
    const FlatTetra *tetras = nullptr;
    const flat_index_t *pointTetraOffsets = nullptr;
    const flat_index_t *pointTetras = nullptr;
    flat_index_t pointCount = 0;
    flat_index_t ownedCount = 0;
    flat_index_t tetraCount = 0;

    VOLT_INLINE_FUNCTION bool IsAlive(flat_index_t tetra) const
    {
        return this->tetras[tetra].points[0] != FLAT_INVALID_INDEX;
    }

    VOLT_INLINE_FUNCTION bool IsOwned(flat_index_t point) const
    {
        return point < this->ownedCount;
    }

    VOLT_INLINE_FUNCTION flat_index_t PointTetraCount(flat_index_t point) const
    {
        return this->pointTetraOffsets[point + 1] - this->pointTetraOffsets[point];
    }

    VOLT_INLINE_FUNCTION flat_index_t PointTetra(flat_index_t point, flat_index_t k) const
    {
        return this->pointTetras[this->pointTetraOffsets[point] + k];
    }
};

/*! \brief Storage of a flat Delaunay mesh, in VOLT vectors. View() is the read-only view of the host's elements;
    View(stage) the view of the elements where a VOLT stage runs, for its loops. */
struct FlatMesh
{
    VOLT::vector<FlatPoint> points;
    VOLT::vector<FlatTetra> tetras;
    VOLT::vector<flat_index_t> pointTetraOffsets;
    VOLT::vector<flat_index_t> pointTetras;
    flat_index_t ownedCount = 0;

    FlatMeshView View() const
    {
        return this->MakeView([](const auto &values) { return values.data(); });
    }

    template<typename Stage>
    FlatMeshView View(Stage &stage) const
    {
        return this->MakeView([&stage](const auto &values) { return stage.Read(values).data(); });
    }

private:
    template<typename Elements>
    FlatMeshView MakeView(const Elements &elements) const
    {
        FlatMeshView view;
        view.points = elements(this->points);
        view.tetras = elements(this->tetras);
        view.pointTetraOffsets = elements(this->pointTetraOffsets);
        view.pointTetras = elements(this->pointTetras);
        view.pointCount = this->points.size();
        view.ownedCount = this->ownedCount;
        view.tetraCount = this->tetras.size();
        return view;
    }
};

namespace detail
{
    template<typename DelaunayT>
    void FillPointsAndTetras(FlatMesh &mesh, const DelaunayT &del)
    {
        mesh.ownedCount = del.Norg_;
        mesh.points.resize(del.points_.size(), VOLT::uninitialized);
        VOLT::vector<FlatPoint> &points = mesh.points;
        for(std::size_t i = 0; i < del.points_.size(); ++i)
        {
            points[i] = ToFlatPoint(del.points_[i]);
        }
        mesh.tetras.resize(del.tetras_.size(), VOLT::uninitialized);
        VOLT::vector<FlatTetra> &tetras = mesh.tetras;
        for(std::size_t t = 0; t < del.tetras_.size(); ++t)
        {
            for(int k = 0; k < 4; ++k)
            {
                tetras[t].points[k] = del.tetras_[t].points[k];
                tetras[t].neighbors[k] = del.tetras_[t].neighbors[k];
            }
        }
        // Free slots keep stale indices until DelaunayLocalBuilder::SetPointTetras clears them.
        for(const std::size_t &t : del.empty_tetras_)
        {
            for(int k = 0; k < 4; ++k)
            {
                tetras[t].points[k] = FLAT_INVALID_INDEX;
                tetras[t].neighbors[k] = FLAT_INVALID_INDEX;
            }
        }
    }
} // namespace detail

//! \brief Builds the point-to-tetrahedra lists in increasing tetrahedron order.
template<typename DelaunayT>
FlatMesh MakeFlatMesh(const DelaunayT &del)
{
    FlatMesh mesh;
    detail::FillPointsAndTetras(mesh, del);
    const flat_index_t ownedCount = mesh.ownedCount;

    const VOLT::vector<FlatTetra> &tetras = mesh.tetras;
    mesh.pointTetraOffsets.assign(ownedCount + 1, 0);
    VOLT::vector<flat_index_t> &offsets = mesh.pointTetraOffsets;
    for(const FlatTetra &tetra : tetras)
    {
        if(tetra.points[0] == FLAT_INVALID_INDEX)
        {
            continue;
        }
        for(int k = 0; k < 4; ++k)
        {
            if(tetra.points[k] < ownedCount)
            {
                ++offsets[tetra.points[k] + 1];
            }
        }
    }
    for(flat_index_t p = 0; p < ownedCount; ++p)
    {
        offsets[p + 1] += offsets[p];
    }

    mesh.pointTetras.resize(offsets[ownedCount], VOLT::uninitialized);
    VOLT::vector<flat_index_t> &pointTetras = mesh.pointTetras;
    std::vector<flat_index_t> next(offsets.begin(), offsets.end() - 1);
    for(flat_index_t t = 0; t < tetras.size(); ++t)
    {
        const FlatTetra &tetra = tetras[t];
        if(tetra.points[0] == FLAT_INVALID_INDEX)
        {
            continue;
        }
        for(int k = 0; k < 4; ++k)
        {
            if(tetra.points[k] < ownedCount)
            {
                pointTetras[next[tetra.points[k]]++] = t;
            }
        }
    }
    return mesh;
}

//! \brief Keeps the given point-to-tetrahedra lists in their order (it decides the face numbering).
template<typename DelaunayT, typename TetraListT>
FlatMesh MakeFlatMesh(const DelaunayT &del, const std::vector<TetraListT> &pointTetras)
{
    FlatMesh mesh;
    detail::FillPointsAndTetras(mesh, del);
    const flat_index_t ownedCount = mesh.ownedCount;

    mesh.pointTetraOffsets.assign(ownedCount + 1, 0);
    VOLT::vector<flat_index_t> &offsets = mesh.pointTetraOffsets;
    for(flat_index_t p = 0; p < ownedCount; ++p)
    {
        offsets[p + 1] = offsets[p] + pointTetras[p].size();
    }
    mesh.pointTetras.resize(offsets[ownedCount], VOLT::uninitialized);
    VOLT::vector<flat_index_t> &lists = mesh.pointTetras;
    for(flat_index_t p = 0; p < ownedCount; ++p)
    {
        std::copy(pointTetras[p].begin(), pointTetras[p].end(), lists.begin() + offsets[p]);
    }
    return mesh;
}

} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_FLAT_MESH_HPP
