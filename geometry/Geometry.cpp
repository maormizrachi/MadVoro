/*! \file Geometry.cpp
  \brief The geometry loops (see Geometry.hpp): the only MadVoro file that runs VOLT stages, so the only one Kokkos'
  compiler sees.
*/
#include "Geometry.hpp"

#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include "VOLT/VOLT.hpp"
#include "kernels/CellMoments.hpp"
#include "kernels/Circumcenter.hpp"
#include "../utils/Predicates3D.hpp"

namespace MadVoro
{
namespace Geometry
{
namespace geometry_detail
{
    // The fixed scratch of the face loops: a ring around one Delaunay edge, and the neighbors of one point
    constexpr int fanCapacity = 64;
    constexpr int acceptedCapacity = 192;
    using LoopFaceScratch = FixedFaceScratch<fanCapacity, acceptedCapacity>;

    // A scratch sized for points with up to maxPointTetras tetrahedra, so that BuildPointFaces cannot overflow it: a
    // ring around one edge is at most the point's tetrahedra plus one, and a point has at most three neighbors per
    // tetrahedron (host only)
    struct SizedFaceScratch
    {
        std::vector<flat_index_t> fan, face, backup, flip, accepted;
        std::vector<FlatPoint> points;
        std::vector<double> diffs, areas;

        FaceScratch View(flat_index_t maxPointTetras)
        {
            const flat_index_t capacity = maxPointTetras + 2;
            if(this->fan.size() < capacity)
            {
                fan.resize(capacity);
                face.resize(capacity);
                backup.resize(capacity);
                flip.resize(capacity);
                points.resize(capacity);
                diffs.resize(capacity);
                areas.resize(capacity);
                accepted.resize(3 * maxPointTetras + 3);
            }
            FaceScratch view;
            view.fan = fan.data();
            view.face = face.data();
            view.backup = backup.data();
            view.flip = flip.data();
            view.points = points.data();
            view.diffs = diffs.data();
            view.areas = areas.data();
            view.capacity = fan.size();
            view.accepted = accepted.data();
            view.acceptedCapacity = accepted.size();
            return view;
        }
    };

    inline SizedFaceScratch &ThreadScratch()
    {
        static thread_local SizedFaceScratch scratch;
        return scratch;
    }
} // namespace geometry_detail

void ComputeCircumcenters(const FlatMesh &mesh, const VOLT::vector<std::uint8_t> &compute, FlatVoronoi &out)
{
    VOLT::Stage stage("madvoro.geometry.circumcenters");
    const FlatMeshView meshView = mesh.View(stage);
    const auto mask = stage.Read(compute);
    FlatVoronoiView view;
    view.vertices = stage.Write(out.vertices).data();
    view.tetraRadius = stage.Write(out.tetraRadius).data();
    view.tetraStatus = stage.Write(out.tetraStatus).data();
    stage.For(mask.size(), VOLT_LAMBDA(std::size_t t) {
        if(mask[t] != 0)
            CircumcenterOfTetra(t, meshView, view);
    });
}

FaceBuildReport ComputeFaces(const FlatMesh &mesh, const VOLT::vector<flat_index_t> &order,
                                    const VOLT::vector<std::uint8_t> &looseAreaCut, FlatVoronoi &out)
{
    using geometry_detail::LoopFaceScratch;
    const flat_index_t pointCount = mesh.ownedCount;
    if(pointCount == 0)
    {
        out.ResizeFaces(0);
        out.faceVertices.clear();
        out.cellFaces.clear();
        out.cellFaceOffsets.assign(1, 0);
        out.cellOrder.clear();
        return FaceBuildReport();
    }
    VOLT::Stage stage("madvoro.geometry.faces");
    const FlatMeshView meshView = mesh.View(stage);
    const auto buildOrder = stage.Read(order);
    const auto loose = stage.Read(looseAreaCut);
    const auto centers = stage.Read(out.vertices);
    VOLT::vector<FaceBuildResult> results(pointCount, VOLT::uninitialized);
    // Each point's face and vertex counts, then (after the prefix sums) its first face and vertex; the last entry
    // becomes the totals
    VOLT::vector<flat_index_t> faceOffsets(pointCount + 1, 0), vertexOffsets(pointCount + 1, 0);
    {
        const auto counted = stage.Write(results);
        const auto faces = stage.Write(faceOffsets);
        const auto vertices = stage.Write(vertexOffsets);
        stage.For(pointCount, VOLT_LAMBDA(std::size_t i) {
            LoopFaceScratch scratch;
            FaceCountSink sink;
            counted[i] = BuildPointFaces(buildOrder[i], meshView, centers.data(), loose.data(), scratch.View(), sink);
            faces[i] = sink.faces;
            vertices[i] = sink.vertices;
        });
    }

    // The points whose rings did not fit the fixed scratch are counted again on the host, with a scratch sized for
    // them; then the earliest failure in build order decides
    std::vector<flat_index_t> overflow;
    {
        const VOLT::vector<FaceBuildResult> &counted = results;
        for(flat_index_t i = 0; i < pointCount; ++i)
            if(counted[i].error == FaceBuildError::ScratchOverflow)
                overflow.push_back(i);
    }
    const FlatMeshView hostMesh = mesh.View();
    const flat_index_t *hostOrder = order.data();
    const std::uint8_t *hostLoose = looseAreaCut.data();
    const FlatPoint *hostCenters = std::as_const(out.vertices).data();
    flat_index_t overflowTetras = 0;
    for(flat_index_t i : overflow)
        overflowTetras = VOLT::Max(overflowTetras, hostMesh.PointTetraCount(hostOrder[i]));
    if(not overflow.empty())
    {
        VOLT::vector<FaceBuildResult> &counted = results;
        VOLT::vector<flat_index_t> &faces = faceOffsets;
        VOLT::vector<flat_index_t> &vertices = vertexOffsets;
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t i = overflow[k];
            FaceCountSink sink;
            counted[i] = BuildPointFaces(hostOrder[i], hostMesh, hostCenters, hostLoose,
                                         geometry_detail::ThreadScratch().View(overflowTetras), sink);
            faces[i] = sink.faces;
            vertices[i] = sink.vertices;
        });
    }
    {
        const VOLT::vector<FaceBuildResult> &counted = results;
        for(flat_index_t i = 0; i < pointCount; ++i)
        {
            if(counted[i].error != FaceBuildError::None)
            {
                FaceBuildReport report;
                report.result = counted[i];
                report.point = hostOrder[i];
                return report;
            }
        }
    }

    const flat_index_t faceCount = stage.ExclusiveScan(faceOffsets);
    const flat_index_t vertexCount = stage.ExclusiveScan(vertexOffsets);
    out.ResizeFaces(faceCount);
    out.faceVertices.assign(vertexCount, 0);
    out.faceVertexOffsets[faceCount] = vertexCount;
    out.cellOrder = order;

    // Second pass: the same faces, written from each point's first face and vertex (the points of the first pass
    // that overflowed its scratch are written on the host below)
    {
        VOLT::vector<std::uint8_t> skip(pointCount, 0);
        for(flat_index_t i : overflow)
            skip[i] = 1;
        const auto skipped = stage.Read(skip);
        const auto firstFace = stage.Read(faceOffsets);
        const auto firstVertex = stage.Read(vertexOffsets);
        // The face arrays the fill writes, from where the loop runs or from the host
        const auto faceView = [&out](const auto &elements) {
            FlatVoronoiView faces;
            faces.faceNeighbor0 = elements(out.faceNeighbor0);
            faces.faceNeighbor1 = elements(out.faceNeighbor1);
            faces.faceVertexOffsets = elements(out.faceVertexOffsets);
            faces.faceVertices = elements(out.faceVertices);
            faces.faceArea = elements(out.faceArea);
            faces.faceCM = elements(out.faceCM);
            return faces;
        };
        const FlatVoronoiView view = faceView([&stage](auto &values) { return stage.Write(values).data(); });
        stage.For(pointCount, VOLT_LAMBDA(std::size_t i) {
            if(skipped[i] != 0)
                return;
            LoopFaceScratch scratch;
            FaceFillSink sink{view, firstFace[i], firstVertex[i]};
            BuildPointFaces(buildOrder[i], meshView, centers.data(), loose.data(), scratch.View(), sink);
        });
        if(not overflow.empty())
        {
            const FlatVoronoiView hostView = faceView([](auto &values) { return values.data(); });
            const VOLT::vector<flat_index_t> &faces = faceOffsets;
            const VOLT::vector<flat_index_t> &vertices = vertexOffsets;
            VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
                const flat_index_t i = overflow[k];
                FaceFillSink sink{hostView, faces[i], vertices[i]};
                BuildPointFaces(hostOrder[i], hostMesh, hostCenters, hostLoose,
                                geometry_detail::ThreadScratch().View(overflowTetras), sink);
            });
        }
    }

    // The face centroids, projected on the plane halfway between the face's two points
    const auto neighbor0 = stage.Read(out.faceNeighbor0);
    const auto neighbor1 = stage.Read(out.faceNeighbor1);
    {
        const auto cm = stage.Write(out.faceCM);
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            cm[f] = ProjectFaceCM(cm[f], meshView.points[neighbor0[f]], meshView.points[neighbor1[f]]);
        });
    }

    // Each owned cell's faces, in increasing face order: counts, a prefix sum, a fill, and a sort of each cell's
    // faces (the fill order depends on the backend)
    out.cellFaceOffsets.assign(pointCount + 1, 0);
    {
        const auto counts = stage.Write(out.cellFaceOffsets);
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            VOLT::AtomicAdd(&counts[neighbor0[f]], flat_index_t(1));
            if(neighbor1[f] < pointCount)
                VOLT::AtomicAdd(&counts[neighbor1[f]], flat_index_t(1));
        });
    }
    const flat_index_t total = stage.ExclusiveScan(out.cellFaceOffsets);
    out.cellFaces.clear(); // filled anew below
    out.cellFaces.resize(total, VOLT::uninitialized);
    VOLT::vector<flat_index_t> cursor(pointCount, VOLT::uninitialized);
    const auto offsets = stage.Read(out.cellFaceOffsets);
    const auto cellFaces = stage.Write(out.cellFaces);
    const auto next = stage.Write(cursor);
    stage.For(pointCount, VOLT_LAMBDA(std::size_t c) { next[c] = offsets[c]; });
    stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
        cellFaces[VOLT::AtomicFetchAdd(&next[neighbor0[f]], flat_index_t(1))] = f;
        if(neighbor1[f] < pointCount)
            cellFaces[VOLT::AtomicFetchAdd(&next[neighbor1[f]], flat_index_t(1))] = f;
    });
    stage.For(pointCount, VOLT_LAMBDA(std::size_t c) {
        const flat_index_t begin = offsets[c];
        const flat_index_t end = offsets[c + 1];
        for(flat_index_t k = begin + 1; k < end; ++k)
        {
            const flat_index_t face = cellFaces[k];
            flat_index_t j = k;
            while(j > begin and cellFaces[j - 1] > face)
            {
                cellFaces[j] = cellFaces[j - 1];
                --j;
            }
            cellFaces[j] = face;
        }
    });
    return FaceBuildReport();
}

void ComputeCellMoments(const FlatMesh &mesh, FlatVoronoi &out)
{
    const flat_index_t cells = out.CellCount();
    // In build order, so that neighboring cells (and the circumcenters they share) are visited together
    const bool ordered = out.cellOrder.size() == cells;
    // Every cell's moments and status are written anew
    out.cellVolume.clear();
    out.cellVolume.resize(cells, VOLT::uninitialized);
    out.cellCM.clear();
    out.cellCM.resize(cells, VOLT::uninitialized);
    out.cellStatus.clear();
    out.cellStatus.resize(cells, VOLT::uninitialized);
    {
        VOLT::Stage stage("madvoro.geometry.moments");
        const FlatMeshView meshView = mesh.View(stage);
        const auto order = stage.Read(out.cellOrder);
        ConstFlatVoronoiView view;
        view.cellFaceOffsets = stage.Read(out.cellFaceOffsets).data();
        view.cellFaces = stage.Read(out.cellFaces).data();
        view.faceVertexOffsets = stage.Read(out.faceVertexOffsets).data();
        view.faceVertices = stage.Read(out.faceVertices).data();
        view.vertices = stage.Read(out.vertices).data();
        view.cellCount = cells;
        const auto volume = stage.Write(out.cellVolume);
        const auto cm = stage.Write(out.cellCM);
        const auto status = stage.Write(out.cellStatus);
        stage.For(cells, VOLT_LAMBDA(std::size_t i) {
            const flat_index_t c = ordered ? order[i] : i;
            status[c] = CellMoments(c, meshView.points[c], view, CertifiedTetraVolume{}, volume[c], cm[c]);
        });
    }

    // The cells the static filter could not certify, with the exact orient3d
    std::vector<flat_index_t> uncertain;
    {
        const VOLT::vector<GeometryStatus> &checked = out.cellStatus;
        for(flat_index_t c = 0; c < cells; ++c)
            if(checked[c] == GeometryStatus::NeedsHost)
                uncertain.push_back(c);
    }
    if(uncertain.empty())
        return;
    const FlatMeshView hostMesh = mesh.View();
    const ConstFlatVoronoiView view = std::as_const(out).View();
    VOLT::vector<GeometryStatus> &statusHost = out.cellStatus;
    VOLT::vector<double> &volumeHost = out.cellVolume;
    VOLT::vector<FlatPoint> &cmHost = out.cellCM;
    const auto exactVolume = [](const FlatPoint &p0, const FlatPoint &p1, const FlatPoint &p2, const FlatPoint &p3,
                                double &tetraVolume) {
        tetraVolume = std::abs(orient3d(std::array<FlatPoint, 4>{{p0, p1, p2, p3}})) / 6.0;
        return GeometryStatus::Ok;
    };
    for(flat_index_t c : uncertain)
        statusHost[c] = CellMoments(c, hostMesh.points[c], view, exactVolume, volumeHost[c], cmHost[c]);
}
} // namespace Geometry
} // namespace MadVoro
