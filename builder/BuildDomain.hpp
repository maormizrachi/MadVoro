// The box cells are built in: its faces, walls and periodic axes
#ifndef MADVORO_BUILDER_BUILD_DOMAIN_HPP
#define MADVORO_BUILDER_BUILD_DOMAIN_HPP

#include <array>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <vector>
#ifdef MADVORO_WITH_MPI
    #include <mpi.h>
#endif // MADVORO_WITH_MPI

#include "elementary/Face3D.hpp"
#include "elementary/PointOps.hpp"
#include "utils/Predicates3D.hpp"

namespace madvoro_runtime_log_detail
{
inline bool Detailed()
{
    char const *const value = std::getenv("RICH_RUNTIME_LOG");
    return value != nullptr && std::string(value) == "detailed";
}
#ifdef MADVORO_WITH_MPI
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
#endif // MADVORO_WITH_MPI
} // namespace madvoro_runtime_log_detail

namespace MadVoro
{

//! What the last BuildPlaneFaces call did on this rank
struct PlaneFaceStats
{
    std::size_t cells = 0;
    std::size_t faces = 0;
    std::size_t droppedEdges = 0;
    std::size_t droppedFaces = 0;
};

template <typename PointT>
PointT MirrorPoint(const Face3D<PointT> &face, const PointT &point)
{
    using namespace MadVoro::fallback;
    PointT normal = CrossProduct(face.vertices[1] - face.vertices[0], face.vertices[2] - face.vertices[0]);
    normal = normal / abs(normal);
    return point - (2 * ScalarProd(point - face.vertices[0], normal)) * normal;
}

template <typename PointT>
bool PointInPoly(const std::vector<Face3D<PointT>> &faces, const PointT &point)
{
    std::array<PointT, 4> vec;
    vec[3] = point;
    for(const Face3D<PointT> &face : faces)
    {
        vec[0] = face.vertices[0];
        vec[1] = face.vertices[1];
        vec[2] = face.vertices[2];
        if(orient3d(vec) > 0)
        {
            return false;
        }
    }
    return true;
}

template <typename PointT>
bool PointInDomain(const PointT &ll, const PointT &ur, const PointT &point)
{
    return point.x > ll.x and point.x < ur.x and point.y > ll.y and point.y < ur.y and point.z > ll.z and point.z < ur.z;
}

//! \brief The translation of a periodic image from the box [ll, ur) (zero inside it)
template <typename PointT>
PointT PeriodicTranslationOf(const PointT &p, const PointT &ll, const PointT &ur, const std::array<bool, 3> &periodic)
{
    PointT translation;
    const PointT L = ur - ll;
    if(periodic[0])
    {
        if(p.x < ll.x)
        {
            translation.x = -L.x;
        }
        else if(p.x >= ur.x)
        {
            translation.x = L.x;
        }
    }
    if(periodic[1])
    {
        if(p.y < ll.y)
        {
            translation.y = -L.y;
        }
        else if(p.y >= ur.y)
        {
            translation.y = L.y;
        }
    }
    if(periodic[2])
    {
        if(p.z < ll.z)
        {
            translation.z = -L.z;
        }
        else if(p.z >= ur.z)
        {
            translation.z = L.z;
        }
    }
    return translation;
}

template <typename PointT>
struct BuildDomain
{
    PointT ll, ur;
    std::vector<Face3D<PointT>> boxFaces; // empty: the box [ll, ur]
    std::vector<Face3D<PointT>> box; // the faces mirrors are made across
    std::vector<PointT> normals; // of `box`
    std::array<bool, 3> periodic = {false, false, false};
    // Wedge geometry options (SetGeneratorPlane / SetAlwaysMirroredFaces / SetPlaneFaces / SetPlaneMesh)
    bool hasGeneratorPlane = false;
    PointT generatorPlaneNormal{};
    double generatorPlaneOffset = 0.0;
    std::vector<std::size_t> alwaysMirroredFaces;
    bool planeFaces = false;
    bool planeMesh = false;
    bool skipAutoAlwaysMirrored = false;

    bool IsWedgeMode(void) const
    {
        return this->hasGeneratorPlane or not this->alwaysMirroredFaces.empty() or this->planeFaces or this->planeMesh;
    }

    bool HasPeriodicBoundaries(void) const
    {
        return this->periodic[0] or this->periodic[1] or this->periodic[2];
    }

    bool IsOutside(const PointT &point) const
    {
        return this->boxFaces.empty() ? not PointInDomain(this->ll, this->ur, point) : not PointInPoly(this->boxFaces, point);
    }

    PointT PeriodicTranslation(const PointT &p) const
    {
        return PeriodicTranslationOf(p, this->ll, this->ur, this->periodic);
    }
};

} // namespace MadVoro

#endif // MADVORO_BUILDER_BUILD_DOMAIN_HPP
