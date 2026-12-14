// Builds cells from a Delaunay tetrahedralization: its circumcenters are the vertices
#ifndef MADVORO_BUILDER_DELAUNAY_LOCAL_BUILDER_HPP
#define MADVORO_BUILDER_DELAUNAY_LOCAL_BUILDER_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
#include <boost/container/flat_set.hpp>
#include <MeshDecomposer3D/hilbert/HilbertOrder3D.hpp>

#include "types.hpp"
#include "VOLT/Host.hpp"
#include "builder/LocalBuilder.hpp"
#include "delaunay/Delaunay2D.hpp"
#include "delaunay/Delaunay3D.hpp"
#include "geometry/FlatMesh.hpp"
#include "geometry/FlatVoronoi.hpp"
#include "geometry/Geometry.hpp"
#include "geometry/HiPrecisionCircumcenter.hpp"
#include "geometry/kernels/Circumcenter.hpp"
#include "utils/container_utils.hpp"
#include "exception/MadVoroException.hpp"

namespace MadVoro
{

template <typename PointT>
class DelaunayLocalBuilder : public LocalBuilder<PointT>
{
public:
    void Build(const std::vector<PointT> &points, const BuildDomain<PointT> &domain, const std::vector<std::size_t> &order) override
    {
        this->lastDomain_ = domain;
        this->cellsNum = points.size();
        this->pointTetras.clear();
        this->R.clear();
        this->centers.clear();
        this->del.Clean();
        this->flatMesh = Geometry::FlatMesh();
        this->order = order;
        if(domain.planeMesh)
        {
            this->BuildLocalPlane(points, domain, this->order);
            this->RefreshPlaneIncidence();
            this->changed = false;
            return;
        }
        if(not points.empty())
        {
            this->R.reserve(points.size() * 11);
            this->centers.reserve(points.size() * 11);
        }
        // a builder with no cells still needs the bounding tetrahedron
        std::pair<PointT, PointT> boundingBox = std::make_pair(domain.ll, domain.ur);
        for(const PointT &point : points)
        {
            boundingBox.first.x = std::min(boundingBox.first.x, point.x);
            boundingBox.second.x = std::max(boundingBox.second.x, point.x);
            boundingBox.first.y = std::min(boundingBox.first.y, point.y);
            boundingBox.second.y = std::max(boundingBox.second.y, point.y);
            boundingBox.first.z = std::min(boundingBox.first.z, point.z);
            boundingBox.second.z = std::max(boundingBox.second.z, point.z);
        }
        this->del.Build(points, boundingBox.second, boundingBox.first, this->order);
        this->R.resize(this->del.tetras_.size(), RADIUS_UNINITIALIZED);
        ContainerOps::conditional_shrink(this->R);
        this->centers.resize(this->R.size());
        ContainerOps::conditional_shrink(this->centers);
        this->SetPointTetras();
        this->changed = false;
    }

    void BuildWithExtras(const std::vector<PointT> &points, const std::vector<PointT> &extras, const BuildDomain<PointT> &domain, const std::vector<std::size_t> &order) override
    {
        this->lastDomain_ = domain;
        this->cellsNum = points.size();
        this->pointTetras.clear();
        this->R.clear();
        this->centers.clear();
        this->del.Clean();
        this->flatMesh = Geometry::FlatMesh();
        this->order = order;
        if(domain.planeMesh)
        {
            this->BuildLocalPlane(points, domain, this->order);
            this->RefreshPlaneIncidence();
            this->changed = false;
            return;
        }
        if(extras.empty() or points.empty())
        {
            this->Build(points, domain, order);
            return;
        }
        this->R.reserve((points.size() + extras.size()) * 11);
        this->centers.reserve((points.size() + extras.size()) * 11);
        std::pair<PointT, PointT> boundingBox = std::make_pair(domain.ll, domain.ur);
        for(const PointT &point : points)
        {
            boundingBox.first.x = std::min(boundingBox.first.x, point.x);
            boundingBox.second.x = std::max(boundingBox.second.x, point.x);
            boundingBox.first.y = std::min(boundingBox.first.y, point.y);
            boundingBox.second.y = std::max(boundingBox.second.y, point.y);
            boundingBox.first.z = std::min(boundingBox.first.z, point.z);
            boundingBox.second.z = std::max(boundingBox.second.z, point.z);
        }
        for(const PointT &mirror : extras)
        {
            boundingBox.first.x = std::min(boundingBox.first.x, mirror.x);
            boundingBox.second.x = std::max(boundingBox.second.x, mirror.x);
            boundingBox.first.y = std::min(boundingBox.first.y, mirror.y);
            boundingBox.second.y = std::max(boundingBox.second.y, mirror.y);
            boundingBox.first.z = std::min(boundingBox.first.z, mirror.z);
            boundingBox.second.z = std::max(boundingBox.second.z, mirror.z);
        }
        const std::size_t N = points.size();
        if(this->order.empty())
        {
            this->order = HilbertOrder3D(points);
        }
        std::vector<std::size_t> combined;
        combined.reserve(N + extras.size());
        if(extras.size() % N == 0)
        {
            const std::size_t faces = extras.size() / N;
            for(const std::size_t &k : this->order)
            {
                combined.push_back(k);
                for(std::size_t f = 0; f < faces; ++f)
                {
                    combined.push_back(N + f * N + k);
                }
            }
        }
        else
        {
            for(const std::size_t &k : this->order)
            {
                combined.push_back(k);
            }
            for(std::size_t e = 0; e < extras.size(); ++e)
            {
                combined.push_back(N + e);
            }
        }
        this->del.BuildWithExtras(points, extras, boundingBox.second, boundingBox.first, combined);
        this->R.resize(this->del.tetras_.size(), RADIUS_UNINITIALIZED);
        ContainerOps::conditional_shrink(this->R);
        this->centers.resize(this->R.size());
        ContainerOps::conditional_shrink(this->centers);
        this->SetPointTetras();
        this->changed = false;
    }

    void Add(const std::vector<PointT> &ghosts) override
    {
        if(ghosts.empty())
        {
            return;
        }
        if(this->lastDomain_.planeMesh)
        {
            const std::size_t first = this->del.points_.size();
            this->del.points_.insert(this->del.points_.end(), ghosts.begin(), ghosts.end());
            std::vector<std::size_t> insertOrder(ghosts.size());
            std::iota(insertOrder.begin(), insertOrder.end(), std::size_t(0));
            if(ghosts.size() > 64)
            {
                insertOrder = HilbertOrder3D(ghosts);
            }
            for(const std::size_t &j : insertOrder)
            {
                if(ghosts[j].z == 0)
                {
                    this->plane_.Insert(ghosts[j].x, ghosts[j].y, first + j);
                }
            }
            this->changed = true;
            return;
        }
        this->del.BuildExtra(ghosts);
        this->changed = true;
    }

    void CellVertices(std::size_t cell, std::vector<PointT> &vertices) override
    {
        this->Update();
        const tetra_vec &tetras = this->pointTetras[cell];
        vertices.resize(tetras.size());
        if(this->lastDomain_.planeMesh)
        {
            for(std::size_t k = 0; k < tetras.size(); ++k)
            {
                double cx = 0, cy = 0, r = 0;
                this->plane_.Circumcircle(tetras[k], cx, cy, r);
                vertices[k] = PointT(cx, cy, 0);
            }
            return;
        }
        for(std::size_t k = 0; k < tetras.size(); ++k)
        {
            const std::size_t tetra = tetras[k];
            if(this->R[tetra] < 0 or not this->del.IsTetraCenterValid(tetra))
            {
                this->ComputeCircumcenter(tetra);
                this->del.MarkTetraCenterValid(tetra);
            }
            vertices[k] = this->centers[tetra];
        }
    }

    double CellRadius(std::size_t cell, const PointT &point) override
    {
        this->Update();
        if(this->lastDomain_.planeMesh)
        {
            double maxRadius = 0;
            for(const std::size_t &tri : this->pointTetras[cell])
            {
                double cx = 0, cy = 0, r = 0;
                this->plane_.Circumcircle(tri, cx, cy, r);
                maxRadius = std::max(maxRadius, r);
            }
            return maxRadius;
        }
        double radius2 = 0;
        for(const std::size_t &tetra : this->pointTetras[cell])
        {
            if(this->R[tetra] < 0 or not this->del.IsTetraCenterValid(tetra))
            {
                this->ComputeCircumcenter(tetra);
                this->del.MarkTetraCenterValid(tetra);
            }
            const PointT d = this->centers[tetra] - point;
            radius2 = std::max(radius2, ScalarProd(d, d));
        }
        return std::sqrt(radius2);
    }

    PlaneFaceStats GetPlaneFaceStats(void) const override
    {
        return this->planeFaceStats_;
    }

    void Finish(Geometry::RawFaces &raw) override
    {
        this->Update();
        Geometry::FlatVoronoi &voronoi = this->vertexStore;
        raw = Geometry::RawFaces();
        raw.points = &this->flatMesh.points;
        raw.vertices = &voronoi.vertices;
        raw.faces = &this->rawFaces;
        raw.order = &this->order;
        raw.cellCount = this->cellsNum;
        if(this->lastDomain_.planeFaces)
        {
            this->BuildPlaneFacesRaw(raw);
            return;
        }
        if(this->cellsNum == 0)
        {
            this->flatMesh = Geometry::FlatMesh();
            voronoi.ResizeCellsAndTetras(0, 0);
            Geometry::BuildRawFaces(this->flatMesh, this->order, this->rawFaces);
            return;
        }
        // the bounding points sit between the cells and the ghosts
        raw.gapBegin = this->cellsNum;
        raw.gapSize = BOUNDING_POINTS;
        const std::size_t tetrasNum = this->del.tetras_.size();
        // a positive R and valid center flag mark a valid cached center
        const bool reuseCenters = this->del.newTetras_.empty() and this->del.changed_tetras_.empty() and this->R.size() >= tetrasNum;

        const bool geometrySerial =
            VOLT::detail::Effective("madvoro.geometry.circumcenters", false).backend == VOLT::Backend::Serial and
            VOLT::detail::Effective("madvoro.geometry.faces", false).backend == VOLT::Backend::Serial;
        if(geometrySerial)
        {
            // Zero-copy Backend::Serial path: avoids copying del.tetras_ and pointTetras into FlatMesh,
            // computes circumcenters in one pass, and builds raw faces in one pass via BuildPointRawFaces.
            this->flatMesh.tetras = VOLT::vector<Geometry::FlatTetra>();
            this->flatMesh.pointTetraOffsets = VOLT::vector<Geometry::flat_index_t>();
            this->flatMesh.pointTetras = VOLT::vector<Geometry::flat_index_t>();
            this->flatMesh.ownedCount = this->cellsNum;
            this->flatMesh.points.clear();
            this->flatMesh.points.resize(this->del.points_.size(), VOLT::uninitialized);
            Geometry::FlatPoint *flatPoints = this->flatMesh.points.data();
            for(std::size_t p = 0; p < this->del.points_.size(); ++p)
            {
                flatPoints[p] = Geometry::ToFlatPoint(this->del.points_[p]);
            }

            voronoi.vertices.clear();
            voronoi.vertices.resize(tetrasNum, VOLT::uninitialized);
            voronoi.tetraRadius = VOLT::vector<double>();
            voronoi.tetraStatus = VOLT::vector<Geometry::GeometryStatus>();
            Geometry::FlatPoint *vertices = voronoi.vertices.data();
            for(std::size_t i = 0; i < tetrasNum; ++i)
            {
                const Tetrahedron &tetra = this->del.tetras_[i];
                if(tetra.isEmpty or not this->HasCell(tetra))
                {
                    vertices[i] = Geometry::FlatPoint{0.0, 0.0, 0.0};
                    continue;
                }
                if(reuseCenters and this->R[i] > 0 and this->del.IsTetraCenterValid(i))
                {
                    vertices[i] = Geometry::ToFlatPoint(this->centers[i]);
                    #ifndef NDEBUG
                        Geometry::FlatPoint check{0.0, 0.0, 0.0};
                        double radius = 0;
                        if(Geometry::Circumcenter(flatPoints[tetra.points[0]], flatPoints[tetra.points[1]], flatPoints[tetra.points[2]], flatPoints[tetra.points[3]], check, radius) == Geometry::GeometryStatus::Ok)
                        {
                            assert(check.x == vertices[i].x and check.y == vertices[i].y and check.z == vertices[i].z);
                        }
                    #endif // NDEBUG
                }
                else
                {
                    Geometry::FlatPoint center{0.0, 0.0, 0.0};
                    double radius = 0;
                    const Geometry::GeometryStatus status = Geometry::Circumcenter(
                        flatPoints[tetra.points[0]], flatPoints[tetra.points[1]],
                        flatPoints[tetra.points[2]], flatPoints[tetra.points[3]], center, radius);
                    if(status == Geometry::GeometryStatus::Ok)
                    {
                        this->centers[i] = PointT(center.x, center.y, center.z);
                        vertices[i] = center;
                    }
                    else
                    {
                        this->HiPrecisionCircumcenter(i);
                        vertices[i] = Geometry::ToFlatPoint(this->centers[i]);
                    }
                }
            }

            struct DirectDelaunayView
            {
                const Tetrahedron *tetras;
                const std::vector<tetra_vec> &pointTetras;

                Geometry::flat_index_t PointTetraCount(Geometry::flat_index_t point) const
                {
                    return this->pointTetras[point].size();
                }

                Geometry::flat_index_t PointTetra(Geometry::flat_index_t point, Geometry::flat_index_t k) const
                {
                    return this->pointTetras[point][k];
                }
            };
            const DirectDelaunayView directView{this->del.tetras_.data(), this->pointTetras};
            this->rawFaces.faceCell.clear();
            this->rawFaces.faceOther.clear();
            this->rawFaces.faceVertexOffsets.clear();
            this->rawFaces.faceVertices.clear();
            this->rawFaces.faceCell.reserve(this->cellsNum * 9);
            this->rawFaces.faceOther.reserve(this->cellsNum * 9);
            this->rawFaces.faceVertexOffsets.reserve(this->cellsNum * 9 + 1);
            this->rawFaces.faceVertices.reserve(this->cellsNum * 54);
            Geometry::RawFacePushSink sink{this->rawFaces.faceCell, this->rawFaces.faceOther, this->rawFaces.faceVertexOffsets, this->rawFaces.faceVertices};
            Geometry::SizedFaceScratch &scratch = Geometry::ThreadFaceScratch();
            const bool hasOrder = this->order.size() == this->cellsNum;
            for(std::size_t i = 0; i < this->cellsNum; ++i)
            {
                const Geometry::flat_index_t p = hasOrder ? this->order[i] : i;
                const Geometry::flat_index_t ntet = directView.PointTetraCount(p);
                const Geometry::FaceBuildResult res = Geometry::BuildPointRawFaces(p, directView, scratch.View(ntet + 2, 3 * ntet + 3), sink);
                if(res.error != Geometry::FaceBuildError::None)
                {
                    Geometry::FaceBuildReport report;
                    report.result = res;
                    report.point = p;
                    this->ThrowFaceError(report);
                }
            }
            this->rawFaces.faceVertexOffsets.push_back(this->rawFaces.faceVertices.size());
            return;
        }

        // PointTetras' order decides the face numbering
        this->flatMesh = Geometry::MakeFlatMesh(this->del, this->pointTetras);
        voronoi.ResizeCellsAndTetras(this->cellsNum, tetrasNum);

        VOLT::vector<std::uint8_t> computeCenter(tetrasNum, 0);
        {
            VOLT::vector<std::uint8_t> &compute = computeCenter;
            VOLT::vector<Geometry::FlatPoint> &vertices = voronoi.vertices;
            VOLT::HostParallelFor("madvoro.build.cells", tetrasNum, [&](std::size_t i)
            {
                if(not this->HasCell(this->del.tetras_[i]))
                {
                    return;
                }
                if(reuseCenters and this->R[i] > 0 and this->del.IsTetraCenterValid(i))
                {
                    vertices[i] = Geometry::ToFlatPoint(this->centers[i]);
                }
                else
                {
                    compute[i] = 1;
                }
            });
        }
        Geometry::ComputeCircumcenters(this->flatMesh, computeCenter, voronoi);
        {
            const VOLT::vector<std::uint8_t> &compute = computeCenter;
            VOLT::vector<Geometry::FlatPoint> &vertices = voronoi.vertices;
            VOLT::vector<Geometry::GeometryStatus> &status = voronoi.tetraStatus;
            VOLT::HostParallelFor("madvoro.build.cells", tetrasNum, [&](std::size_t i)
            {
                if(compute[i] != 0)
                {
                    if(status[i] == Geometry::GeometryStatus::Ok)
                    {
                        this->centers[i] = PointT(vertices[i].x, vertices[i].y, vertices[i].z);
                    }
                    return;
                }
                #ifndef NDEBUG
                    if(this->HasCell(this->del.tetras_[i]))
                    {
                        const Geometry::FlatMeshView mesh = this->flatMesh.View();
                        Geometry::FlatPoint check{0.0, 0.0, 0.0};
                        double radius = 0;
                        const Tetrahedron &tetra = this->del.tetras_[i];
                        if(Geometry::Circumcenter(mesh.points[tetra.points[0]], mesh.points[tetra.points[1]], mesh.points[tetra.points[2]], mesh.points[tetra.points[3]], check, radius) == Geometry::GeometryStatus::Ok)
                        {
                            assert(check.x == vertices[i].x and check.y == vertices[i].y and check.z == vertices[i].z);
                        }
                    }
                #endif // NDEBUG
            });
            for(std::size_t i = 0; i < tetrasNum; ++i)
            {
                if(status[i] == Geometry::GeometryStatus::NeedsHost)
                {
                    this->HiPrecisionCircumcenter(i);
                    vertices[i] = Geometry::ToFlatPoint(this->centers[i]);
                    status[i] = Geometry::GeometryStatus::Ok;
                }
            }
        }

        const Geometry::FaceBuildReport report = Geometry::BuildRawFaces(this->flatMesh, this->order, this->rawFaces);
        if(report.result.error != Geometry::FaceBuildError::None)
        {
            this->ThrowFaceError(report);
        }
    }

    void ShrinkToFit(void) override
    {
        this->pointTetras.shrink_to_fit();
        this->R.shrink_to_fit();
        this->centers.shrink_to_fit();
        this->del.ShrinkToFit();
    }

    void ReleaseMemory(void) override
    {
        ContainerOps::release_container_memory(this->pointTetras);
        ContainerOps::release_container_memory(this->R);
        ContainerOps::release_container_memory(this->centers);
        this->flatMesh = Geometry::FlatMesh();
        this->vertexStore = Geometry::FlatVoronoi();
        this->rawFaces.Release();
        this->planeRequiredFaces_ = VOLT::vector<std::uint8_t>();
        this->del.ReleaseMemory();
    }

    void ReleaseScratch(void) override
    {
        this->vertexStore = Geometry::FlatVoronoi();
        this->rawFaces.Release();
        this->planeRequiredFaces_ = VOLT::vector<std::uint8_t>();
    }

    void ReleaseFlatMesh(void) override
    {
        this->flatMesh = Geometry::FlatMesh();
    }

    //! \brief The mesh the last Finish built the cells from (materialized lazily if built on Serial)
    const Geometry::FlatMesh &GetFlatMesh(void) const
    {
        if(this->flatMesh.tetras.empty() and not this->del.tetras_.empty())
        {
            this->flatMesh = Geometry::MakeFlatMesh(this->del, this->pointTetras);
        }
        return this->flatMesh;
    }

private:
    static constexpr std::size_t BOUNDING_POINTS = 4;

    bool HasCell(const Tetrahedron &tetra) const
    {
        for(std::size_t i = 0; i < 4; ++i)
        {
            if(tetra.points[i] < this->cellsNum)
            {
                return true;
            }
        }
        return false;
    }

    // the tetrahedra the added points changed, before the next use
    void Update(void)
    {
        if(not this->changed)
        {
            return;
        }
        if(this->lastDomain_.planeMesh)
        {
            this->RefreshPlaneIncidence();
            this->changed = false;
            return;
        }
        this->R.resize(this->del.tetras_.size(), RADIUS_UNINITIALIZED);
        ContainerOps::conditional_shrink(this->R);
        this->centers.resize(this->R.size());
        ContainerOps::conditional_shrink(this->centers);
        this->SetPointTetras();
        this->changed = false;
    }

    static constexpr std::size_t PLANE_AXIS_MIRROR_LABEL = (std::size_t(1) << 63);
    static constexpr double PLANE_FACE_EDGE_TOLERANCE = 1e-12;

    void BuildLocalPlane(const std::vector<PointT> &activePoints, const BuildDomain<PointT> &domain, std::vector<std::size_t> &order)
    {
        if(domain.HasPeriodicBoundaries() or domain.alwaysMirroredFaces.size() != 2)
        {
            MadVoro::Exception::MadVoroException eo("BuildLocalPlane: a plane mesh needs two always-mirrored faces and no periodicity");
            eo.addEntry("Always-mirrored faces", domain.alwaysMirroredFaces.size());
            throw eo;
        }
        const std::size_t N = activePoints.size();
        this->del.points_ = activePoints;
        const PointT span = domain.ur - domain.ll;
        for(std::size_t i = 0; i < 4; ++i)
        {
            this->del.points_.push_back(domain.ur + static_cast<double>(10 + i) * span);
        }
        for(const std::size_t &faceIdx : domain.alwaysMirroredFaces)
        {
            if(faceIdx >= domain.box.size())
            {
                MadVoro::Exception::MadVoroException eo("BuildLocalPlane: always-mirrored face index out of range");
                eo.addEntry("Face index", faceIdx);
                eo.addEntry("Number of box faces", domain.box.size());
                throw eo;
            }
            for(const PointT &point : activePoints)
            {
                this->del.points_.push_back(MirrorPoint(domain.box[faceIdx], point));
            }
        }
        if(order.empty() and N > 0)
        {
            order = HilbertOrder3D(activePoints);
        }
        const double width = domain.ur.x - domain.ll.x, height = domain.ur.y - domain.ll.y;
        this->plane_.Reset(domain.ll.x - width, domain.ur.x + width, domain.ll.y - height - std::abs(domain.ur.y), domain.ur.y + height);
        for(const std::size_t &k : order)
        {
            this->plane_.Insert(activePoints[k].x, activePoints[k].y, k);
        }
        for(const std::size_t &k : order)
        {
            if(activePoints[k].y != 0)
            {
                this->plane_.Insert(activePoints[k].x, -activePoints[k].y, k | PLANE_AXIS_MIRROR_LABEL);
            }
        }
    }

    void RefreshPlaneIncidence(void)
    {
        this->pointTetras.resize(this->cellsNum);
        for(tetra_vec &triangles : this->pointTetras)
        {
            triangles.clear();
        }
        const std::vector<typename Delaunay2D<PointT>::Triangle> &triangles = this->plane_.Triangles();
        for(std::size_t t = 0; t < triangles.size(); ++t)
        {
            for(const std::size_t &vertex : triangles[t].vertices)
            {
                const std::size_t label = this->plane_.Label(vertex);
                if(label < this->cellsNum)
                {
                    this->pointTetras[label].push_back(t);
                }
            }
        }
    }

    void BuildPlaneFacesRaw(Geometry::RawFaces &raw)
    {
        using namespace MadVoro::fallback;
        constexpr std::size_t axisEdge = std::numeric_limits<std::size_t>::max(), openEdge = axisEdge - 1;
        const BuildDomain<PointT> &domain = this->lastDomain_;
        if(not domain.hasGeneratorPlane or domain.generatorPlaneNormal.x != 0 or domain.generatorPlaneNormal.y != 0
            or domain.generatorPlaneOffset != 0 or domain.alwaysMirroredFaces.size() != 2 or domain.HasPeriodicBoundaries())
        {
            MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: needs the generator plane z = 0, two always-mirrored faces and no periodicity");
            eo.addEntry("Generator plane", domain.hasGeneratorPlane);
            eo.addEntry("Always-mirrored faces", domain.alwaysMirroredFaces.size());
            throw eo;
        }
        const std::vector<Face3D<PointT>> &wallFaces = domain.boxFaces.empty() ? domain.box : domain.boxFaces;
        std::array<const Face3D<PointT>*, 2> walls;
        std::array<PointT, 2> wallNormals;
        for(std::size_t f = 0; f < 2; ++f)
        {
            if(domain.alwaysMirroredFaces[f] >= wallFaces.size())
            {
                MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: always-mirrored face index out of range");
                eo.addEntry("Face index", domain.alwaysMirroredFaces[f]);
                eo.addEntry("Number of box faces", wallFaces.size());
                throw eo;
            }
            walls[f] = &wallFaces[domain.alwaysMirroredFaces[f]];
            const PointT &origin = walls[f]->vertices[0];
            PointT normal = CrossProduct(walls[f]->vertices[1] - origin, walls[f]->vertices[2] - origin);
            wallNormals[f] = normal / abs(normal);
            if(std::abs(wallNormals[f].x) > 1e-12 or std::abs(wallNormals[f].z) < 1e-12 or origin.y != 0 or origin.z != 0)
            {
                MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a wall does not pass through the x-axis");
                eo.addEntry("Face index", domain.alwaysMirroredFaces[f]);
                eo.addEntry("Normal", wallNormals[f]);
                eo.addEntry("First vertex", origin);
                throw eo;
            }
        }
        auto lift = [&walls, &wallNormals](std::size_t f, double x, double y) -> Geometry::FlatPoint
        {
            const PointT &origin = walls[f]->vertices[0];
            const PointT &normal = wallNormals[f];
            const double z = (y == 0) ? 0.0 : origin.z - (normal.x * (x - origin.x) + normal.y * (y - origin.y)) / normal.z;
            return Geometry::FlatPoint{x, y, z};
        };

        this->flatMesh = Geometry::FlatMesh();
        this->flatMesh.points.resize(this->del.points_.size());
        for(std::size_t i = 0; i < this->del.points_.size(); ++i)
        {
            this->flatMesh.points[i] = Geometry::ToFlatPoint(this->del.points_[i]);
        }
        this->vertexStore.vertices.clear();
        this->rawFaces.Release();
        this->planeRequiredFaces_.clear();
        this->planeFaceStats_ = PlaneFaceStats();
        this->planeFaceStats_.cells = this->cellsNum;

        raw.points = &this->flatMesh.points;
        raw.vertices = &this->vertexStore.vertices;
        raw.faces = &this->rawFaces;
        raw.order = &this->order;
        raw.cellCount = this->cellsNum;
        raw.gapBegin = this->cellsNum;
        raw.gapSize = BOUNDING_POINTS;
        raw.zeroAreaCutOnly = true;
        raw.requiredFaces = &this->planeRequiredFaces_;

        if(this->cellsNum == 0)
        {
            this->rawFaces.faceVertexOffsets.push_back(0);
            return;
        }

        std::vector<std::size_t> inPlane;
        std::vector<std::array<double, 2>> polygon, clipped;
        std::vector<std::size_t> labels, clippedLabels;
        auto pushRawFace = [&](std::size_t cell, std::size_t other, const std::vector<Geometry::flat_index_t> &ring, std::uint8_t required)
        {
            this->rawFaces.faceCell.push_back(cell);
            this->rawFaces.faceOther.push_back(other);
            this->rawFaces.faceVertexOffsets.push_back(this->rawFaces.faceVertices.size());
            for(const Geometry::flat_index_t v : ring)
            {
                this->rawFaces.faceVertices.push_back(v);
            }
            this->planeRequiredFaces_.push_back(required);
        };
        std::vector<Geometry::flat_index_t> ring;

        for(std::size_t cell = 0; cell < this->cellsNum; ++cell)
        {
            const PointT &point = this->del.points_[cell];
            if(point.z != 0)
            {
                MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: a generator is off the plane z = 0");
                eo.addEntry("Cell", cell);
                eo.addEntry("Point", point);
                throw eo;
            }
            const std::array<PointT, 2> ownMirrors = {MirrorPoint(*walls[0], point), MirrorPoint(*walls[1], point)};
            std::array<std::size_t, 2> mirrorIndices = {axisEdge, axisEdge};
            inPlane.clear();
            if(domain.planeMesh)
            {
                for(const std::size_t &triangleIdx : this->pointTetras[cell])
                {
                    for(const std::size_t &vertex : this->plane_.Triangles()[triangleIdx].vertices)
                    {
                        const std::size_t label = this->plane_.Label(vertex);
                        if(label != cell and label < this->del.points_.size())
                        {
                            inPlane.push_back(label);
                        }
                    }
                }
                for(std::size_t f = 0; f < 2; ++f)
                {
                    const std::size_t index = this->cellsNum + 4 + f * this->cellsNum + cell;
                    if(index < this->del.points_.size() and this->del.points_[index] == ownMirrors[f])
                    {
                        mirrorIndices[f] = index;
                    }
                }
            }
            else
            {
                for(const std::size_t &tetraIdx : this->pointTetras[cell])
                {
                    for(const std::size_t &other : this->del.tetras_[tetraIdx].points)
                    {
                        if(other == cell or (other >= this->cellsNum and other < this->cellsNum + 4))
                        {
                            continue;
                        }
                        const PointT &otherPoint = this->del.points_[other];
                        if(otherPoint.z == 0)
                        {
                            inPlane.push_back(other);
                        }
                        for(std::size_t f = 0; f < 2; ++f)
                        {
                            if(otherPoint == ownMirrors[f])
                            {
                                mirrorIndices[f] = other;
                            }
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

            double reach = 0;
            for(const std::size_t &other : inPlane)
            {
                reach = std::max(reach, std::hypot(this->del.points_[other].x - point.x, this->del.points_[other].y - point.y));
            }
            double vertexReach = 0;
            if(domain.planeMesh)
            {
                for(const std::size_t &triangleIdx : this->pointTetras[cell])
                {
                    double cx = 0, cy = 0, radius = 0;
                    this->plane_.Circumcircle(triangleIdx, cx, cy, radius);
                    vertexReach = std::max(vertexReach, std::hypot(cx - point.x, cy - point.y));
                }
            }
            const double half = std::max(10 * reach, 2 * vertexReach);
            polygon = {{point.x - half, 0}, {point.x + half, 0}, {point.x + half, point.y + half}, {point.x - half, point.y + half}};
            labels = {axisEdge, openEdge, openEdge, openEdge};
            for(const std::size_t &other : inPlane)
            {
                const PointT &otherPoint = this->del.points_[other];
                const double nx = otherPoint.x - point.x, ny = otherPoint.y - point.y;
                const double mx = 0.5 * (otherPoint.x + point.x), my = 0.5 * (otherPoint.y + point.y);
                if(nx == 0 and ny == 0)
                {
                    continue;
                }
                clipped.clear();
                clippedLabels.clear();
                const std::size_t n = polygon.size();
                for(std::size_t k = 0; k < n; ++k)
                {
                    const std::array<double, 2> &a = polygon[k], &b = polygon[(k + 1) % n];
                    const double da = (a[0] - mx) * nx + (a[1] - my) * ny, db = (b[0] - mx) * nx + (b[1] - my) * ny;
                    if(da <= 0)
                    {
                        if(db > 0 and da < 0)
                        {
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
                        const double s = da / (da - db);
                        clipped.push_back({a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])});
                        clippedLabels.push_back(labels[k]);
                    }
                }
                polygon.swap(clipped);
                labels.swap(clippedLabels);
            }
            const std::size_t n = polygon.size();
            if(n < 3 or std::find(labels.begin(), labels.end(), openEdge) != labels.end())
            {
                MadVoro::Exception::MadVoroException eo("BuildPlaneFaces: the in-plane polygon of a cell is not closed");
                eo.addEntry("Cell", cell);
                eo.addEntry("Point", point);
                eo.addEntry("Polygon vertices", n);
                eo.addEntry("In-plane neighbors", inPlane.size());
                eo.addEntry("Norg", this->cellsNum);
                eo.addEntry("Point store size", this->del.points_.size());
                for(const std::size_t &other : inPlane)
                {
                    eo.addEntry("neighbor " + std::to_string(other), this->del.points_[other]);
                }
                if(domain.planeMesh)
                {
                    for(const std::size_t &triangleIdx : this->pointTetras[cell])
                    {
                        double cx = 0, cy = 0, radius = 0;
                        this->plane_.Circumcircle(triangleIdx, cx, cy, radius);
                        std::string vertices;
                        for(const std::size_t &vertex : this->plane_.Triangles()[triangleIdx].vertices)
                        {
                            vertices += (this->plane_.IsSuper(vertex) ? " super " : " ") + std::to_string(this->plane_.Label(vertex));
                        }
                        eo.addEntry("triangle " + std::to_string(triangleIdx) + " labels" + vertices + ", circumradius", radius);
                    }
                }
                for(std::size_t k = 0; k < n; ++k)
                {
                    eo.addEntry("polygon " + std::to_string(k) + (labels[k] == openEdge ? " (open side) x" : " x"), polygon[k][0]);
                    eo.addEntry("polygon " + std::to_string(k) + " y", polygon[k][1]);
                }
                throw eo;
            }

            const std::size_t first = this->vertexStore.vertices.size();
            for(std::size_t k = 0; k < n; ++k)
            {
                this->vertexStore.vertices.push_back(lift(0, polygon[k][0], polygon[k][1]));
                this->vertexStore.vertices.push_back(lift(1, polygon[k][0], polygon[k][1]));
            }
            for(std::size_t k = 0; k < n; ++k)
            {
                const std::size_t other = labels[k];
                if(other == axisEdge or (other < this->cellsNum and other < cell))
                {
                    continue;
                }
                const std::size_t next = (k + 1) % n;
                const PointT &otherPoint = this->del.points_[other];
                if(std::hypot(polygon[next][0] - polygon[k][0], polygon[next][1] - polygon[k][1])
                    < PLANE_FACE_EDGE_TOLERANCE * std::hypot(otherPoint.x - point.x, otherPoint.y - point.y))
                {
                    ++this->planeFaceStats_.droppedEdges;
                    continue;
                }
                ring.assign({first + 2 * k, first + 2 * next, first + 2 * next + 1, first + 2 * k + 1});
                pushRawFace(cell, other, ring, 0);
            }
            for(std::size_t f = 0; f < 2; ++f)
            {
                ring.clear();
                for(std::size_t k = 0; k < n; ++k)
                {
                    ring.push_back(first + 2 * k + f);
                }
                pushRawFace(cell, mirrorIndices[f], ring, 1);
            }
        }
        this->rawFaces.faceVertexOffsets.push_back(this->rawFaces.faceVertices.size());
    }

    // updates each cell's tetrahedra after the Delaunay changed
    void SetPointTetras(void)
    {
        std::vector<Tetrahedron> &tetras = this->del.tetras_;
        this->pointTetras.resize(this->cellsNum);
        ContainerOps::conditional_shrink(this->pointTetras);
        // empty tetrahedra are not relevant
        for(const std::size_t &empty : this->del.empty_tetras_)
        {
            Tetrahedron &tetra = tetras[empty];
            for(std::size_t i = 0; i < 4; ++i)
            {
                if(tetra.points[i] < this->cellsNum)
                {
                    tetra_vec &tetrasOfPoint = this->pointTetras[tetra.points[i]];
                    auto it = std::find(tetrasOfPoint.begin(), tetrasOfPoint.end(), empty);
                    if(it != tetrasOfPoint.end())
                    {
                        *it = tetrasOfPoint.back();
                        tetrasOfPoint.pop_back();
                    }
                }
                tetra.points[i] = std::numeric_limits<std::size_t>::max();
                tetra.neighbors[i] = std::numeric_limits<std::size_t>::max();
            }
        }
        for(const std::pair<std::size_t, Tetrahedron> &changedTetra : this->del.changed_tetras_)
        {
            const std::size_t &tetraIndex = changedTetra.first;
            const Tetrahedron &tetra = changedTetra.second;
            for(std::size_t i = 0; i < 4; ++i)
            {
                if(tetra.points[i] < this->cellsNum)
                {
                    tetra_vec &tetrasOfPoint = this->pointTetras[tetra.points[i]];
                    auto it = std::find(tetrasOfPoint.begin(), tetrasOfPoint.end(), tetraIndex);
                    if(it != tetrasOfPoint.end())
                    {
                        *it = tetrasOfPoint.back();
                        tetrasOfPoint.pop_back();
                    }
                }
            }
        }
        for(const std::size_t &i : this->del.newTetras_)
        {
            Tetrahedron &tetra = tetras[i];
            this->R[i] = RADIUS_UNINITIALIZED;
            if(not tetra.newTetra)
            {
                continue;
            }
            tetra.newTetra = false;
            for(int j = 0; j < 4; ++j)
            {
                if(tetra.points[j] < this->cellsNum)
                {
                    this->pointTetras[tetra.points[j]].push_back(i);
                }
            }
        }
        this->del.changed_tetras_.clear();
        this->del.newTetras_.clear();
    }

    // a tetrahedron's circumcenter and circumradius, on first use
    void ComputeCircumcenter(std::size_t index)
    {
        const Tetrahedron &tetra = this->del.tetras_[index];
        Geometry::FlatPoint center{0.0, 0.0, 0.0};
        double radius = 0;
        const Geometry::GeometryStatus status = Geometry::Circumcenter(Geometry::ToFlatPoint(this->del.points_[tetra.points[0]]), Geometry::ToFlatPoint(this->del.points_[tetra.points[1]]), Geometry::ToFlatPoint(this->del.points_[tetra.points[2]]), Geometry::ToFlatPoint(this->del.points_[tetra.points[3]]), center, radius);
        this->centers[index] = PointT(center.x, center.y, center.z);
        this->R[index] = (status == Geometry::GeometryStatus::Ok) ? radius : this->HiPrecisionCircumcenter(index);
        if(std::isnan(this->R[index]) or not std::isfinite(this->R[index]))
        {
            MadVoro::Exception::MadVoroException eo("DelaunayLocalBuilder: the circumradius of a tetrahedron is invalid");
            eo.addEntry("Radius", this->R[index]);
            eo.addEntry("Tetra Index", index);
            eo.addEntry("Tetra Points Indices", std::vector({tetra.points[0], tetra.points[1], tetra.points[2], tetra.points[3]}));
            eo.addEntry("Tetra Points", std::vector({this->del.points_[tetra.points[0]], this->del.points_[tetra.points[1]], this->del.points_[tetra.points[2]], this->del.points_[tetra.points[3]]}));
            eo.addEntry("Cells", this->cellsNum);
            throw eo;
        }
    }

    // the circumcenter of a tetrahedron the double precision kernel cannot certify; returns the circumradius
    double HiPrecisionCircumcenter(std::size_t index)
    {
        const Tetrahedron &tetra = this->del.tetras_[index];
        std::array<Geometry::FlatPoint, 4> points;
        for(int k = 0; k < 4; ++k)
        {
            points[k] = Geometry::ToFlatPoint(this->del.points_[tetra.points[k]]);
        }
        Geometry::FlatPoint center{0.0, 0.0, 0.0};
        const double radius = Geometry::HiPrecisionCircumcenter(points, center);
        this->centers[index] = PointT(center.x, center.y, center.z);
        return radius;
    }

    void ThrowFaceError(const Geometry::FaceBuildReport &report) const
    {
        const std::size_t point = report.point;
        const std::size_t other = report.result.other;
        std::string message = "DelaunayLocalBuilder: face construction failed";
        switch(report.result.error)
        {
            case Geometry::FaceBuildError::BadNextLoopTetra:
                message = "Bad NextLoopTetra";
                break;
            case Geometry::FaceBuildError::FanTooLong:
                message = "DelaunayLocalBuilder: the tetrahedron fan around a face visited more tetrahedra than the point has";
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
            eo.addEntry("tetras of point", this->pointTetras[point].size());
        }
        eo.addEntry("point", point);
        eo.addEntry("point_other", other);
        eo.addEntry("Cells", this->cellsNum);
        eo.addEntry("Point", this->del.points_[point]);
        if(other < this->del.points_.size())
        {
            eo.addEntry("Point other", this->del.points_[other]);
        }
        throw eo;
    }

    std::size_t cellsNum = 0;
    // the cells' points, the 4 bounding points, then the ghosts
    Delaunay3D<PointT> del;
    std::vector<std::size_t> order; // the cells' Hilbert order
    std::vector<tetra_vec> pointTetras; // each cell's tetrahedra
    std::vector<double> R; // each tetrahedron's circumradius (negative: not computed)
    std::vector<PointT> centers; // each tetrahedron's circumcenter
    bool changed = false; // points were added since the tetrahedra lists were updated
    mutable Geometry::FlatMesh flatMesh;
    Geometry::FlatVoronoi vertexStore; // the last Finish's vertices (the circumcenters), which its raw faces refer to
    Geometry::RawFaceArrays rawFaces; // the last Finish's
    Delaunay2D<PointT> plane_; // the in-plane triangulation of a plane build (SetPlaneMesh)
    BuildDomain<PointT> lastDomain_;
    PlaneFaceStats planeFaceStats_;
    VOLT::vector<std::uint8_t> planeRequiredFaces_;
};

} // namespace MadVoro

#endif // MADVORO_BUILDER_DELAUNAY_LOCAL_BUILDER_HPP
