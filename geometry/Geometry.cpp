/*! \file Geometry.cpp
  \brief The Delaunay builder's geometry loops (see Geometry.hpp).
*/
#include "Geometry.hpp"

#include <vector>

#include "VOLT/VOLT.hpp"
#include "kernels/Circumcenter.hpp"

namespace MadVoro
{
namespace Geometry
{
namespace geometry_detail
{
    // The fixed scratch of the raw face loops: a ring around one Delaunay edge, and the neighbors of one point
    using LoopFaceScratch = FixedFaceScratch<64, 192>;
} // namespace geometry_detail

void ComputeCircumcenters(const FlatMesh &mesh, const VOLT::vector<std::uint8_t> &compute, FlatVoronoi &out)
{
    if(VOLT::detail::Effective("madvoro.geometry.circumcenters", false).backend == VOLT::Backend::Serial)
    {
        const FlatMeshView meshView = mesh.View();
        const std::uint8_t *mask = compute.data();
        const std::size_t n = compute.size();
        FlatVoronoiView view;
        view.vertices = out.vertices.data();
        view.tetraRadius = out.tetraRadius.data();
        view.tetraStatus = out.tetraStatus.data();
        for(std::size_t t = 0; t < n; ++t)
        {
            if(mask[t] != 0)
                CircumcenterOfTetra(t, meshView, view);
        }
        return;
    }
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

FaceBuildReport BuildRawFaces(const FlatMesh &mesh, const std::vector<flat_index_t> &order, RawFaceArrays &raw)
{
    using geometry_detail::LoopFaceScratch;
    const flat_index_t pointCount = mesh.ownedCount;
    raw.faceCell.clear();
    raw.faceOther.clear();
    raw.faceVertices.clear();
    raw.faceVertexOffsets.clear();
    if(pointCount == 0)
    {
        raw.faceVertexOffsets.assign(1, 0);
        return FaceBuildReport();
    }
    if(VOLT::detail::Effective("madvoro.geometry.faces", false).backend == VOLT::Backend::Serial)
    {
        const FlatMeshView hostMesh = mesh.View();
        raw.faceCell.reserve(pointCount * 9);
        raw.faceOther.reserve(pointCount * 9);
        raw.faceVertexOffsets.reserve(pointCount * 9 + 1);
        raw.faceVertices.reserve(pointCount * 54);
        RawFacePushSink sink{raw.faceCell, raw.faceOther, raw.faceVertexOffsets, raw.faceVertices};
        SizedFaceScratch &scratch = ThreadFaceScratch();
        for(flat_index_t i = 0; i < pointCount; ++i)
        {
            const flat_index_t p = order[i];
            const flat_index_t ntet = hostMesh.PointTetraCount(p);
            const FaceBuildResult res = BuildPointRawFaces(p, hostMesh, scratch.View(ntet + 2, 3 * ntet + 3), sink);
            if(res.error != FaceBuildError::None)
            {
                FaceBuildReport report;
                report.result = res;
                report.point = p;
                return report;
            }
        }
        raw.faceVertexOffsets.push_back(raw.faceVertices.size());
        return FaceBuildReport();
    }
    VOLT::Stage stage("madvoro.geometry.faces");
    const VOLT::vector<flat_index_t> orderOnLoops(order.begin(), order.end());
    const FlatMeshView meshView = mesh.View(stage);
    const auto buildOrder = stage.Read(orderOnLoops);
    VOLT::vector<FaceBuildResult> results(pointCount, VOLT::uninitialized);
    // Each point's face and vertex counts, then (after the prefix sums) its first face and vertex
    VOLT::vector<flat_index_t> faceOffsets(pointCount, VOLT::uninitialized), vertexOffsets(pointCount, VOLT::uninitialized);
    {
        const auto counted = stage.Write(results);
        const auto faces = stage.Write(faceOffsets);
        const auto vertices = stage.Write(vertexOffsets);
        stage.For(pointCount, VOLT_LAMBDA(std::size_t i) {
            LoopFaceScratch scratch;
            RawFaceCountSink sink;
            counted[i] = BuildPointRawFaces(buildOrder[i], meshView, scratch.View(), sink);
            faces[i] = sink.faces;
            vertices[i] = sink.vertices;
        });
    }

    // The points whose rings did not fit the fixed scratch are counted again on the host, with a scratch sized for
    // them (a ring around an edge is at most the point's tetrahedra and one more, and a point has at most three
    // neighbors per tetrahedron); then the earliest failure in build order decides
    std::vector<flat_index_t> overflow;
    {
        const VOLT::vector<FaceBuildResult> &counted = results;
        for(flat_index_t i = 0; i < pointCount; ++i)
            if(counted[i].error == FaceBuildError::ScratchOverflow)
                overflow.push_back(i);
    }
    const FlatMeshView hostMesh = mesh.View();
    flat_index_t overflowTetras = 0;
    for(flat_index_t i : overflow)
        overflowTetras = VOLT::Max(overflowTetras, hostMesh.PointTetraCount(order[i]));
    const auto hostScratch = [overflowTetras]() { return ThreadFaceScratch().View(overflowTetras + 2, 3 * overflowTetras + 3); };
    if(not overflow.empty())
    {
        VOLT::vector<FaceBuildResult> &counted = results;
        VOLT::vector<flat_index_t> &faces = faceOffsets;
        VOLT::vector<flat_index_t> &vertices = vertexOffsets;
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t i = overflow[k];
            RawFaceCountSink sink;
            counted[i] = BuildPointRawFaces(order[i], hostMesh, hostScratch(), sink);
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
                report.point = order[i];
                return report;
            }
        }
    }

    const flat_index_t faceCount = stage.ExclusiveScan(faceOffsets);
    const flat_index_t vertexCount = stage.ExclusiveScan(vertexOffsets);
    raw.faceCell.resize(faceCount, VOLT::uninitialized);
    raw.faceOther.resize(faceCount, VOLT::uninitialized);
    raw.faceVertices.resize(vertexCount, VOLT::uninitialized);
    raw.faceVertexOffsets.resize(faceCount + 1, VOLT::uninitialized);
    // (the last offset; the fill writes the others)
    stage.Fill(raw.faceVertexOffsets, vertexCount);

    // Second pass: the same faces, written from each point's first face and vertex (the points of the first pass that
    // overflowed its scratch are written on the host below)
    VOLT::vector<std::uint8_t> skip(pointCount, 0);
    for(flat_index_t i : overflow)
        skip[i] = 1;
    const auto skipped = stage.Read(skip);
    const auto firstFace = stage.Read(faceOffsets);
    const auto firstVertex = stage.Read(vertexOffsets);
    // The arrays the fill writes, from where the loop runs or from the host
    const auto fillSink = [&raw](const auto &elements, flat_index_t face, flat_index_t vertex) {
        return RawFaceFillSink{elements(raw.faceCell), elements(raw.faceOther), elements(raw.faceVertexOffsets), elements(raw.faceVertices), face, vertex};
    };
    const RawFaceFillSink loopSink = fillSink([&stage](auto &values) { return stage.Write(values).data(); }, 0, 0);
    stage.For(pointCount, VOLT_LAMBDA(std::size_t i) {
        if(skipped[i] != 0)
            return;
        LoopFaceScratch scratch;
        RawFaceFillSink sink = loopSink;
        sink.face = firstFace[i];
        sink.vertex = firstVertex[i];
        BuildPointRawFaces(buildOrder[i], meshView, scratch.View(), sink);
    });
    if(not overflow.empty())
    {
        const VOLT::vector<flat_index_t> &faces = faceOffsets;
        const VOLT::vector<flat_index_t> &vertices = vertexOffsets;
        const RawFaceFillSink hostSink = fillSink([](auto &values) { return values.data(); }, 0, 0);
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t i = overflow[k];
            RawFaceFillSink sink = hostSink;
            sink.face = faces[i];
            sink.vertex = vertices[i];
            BuildPointRawFaces(order[i], hostMesh, hostScratch(), sink);
        });
    }
    return FaceBuildReport();
}
} // namespace Geometry
} // namespace MadVoro
