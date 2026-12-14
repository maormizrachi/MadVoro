/*! \file FaceStage.cpp
  \brief The shared tessellation stage's loops (see FaceStage.hpp).
*/
#include "FaceStage.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <utility>
#include <vector>

#include "VOLT/VOLT.hpp"
#include "kernels/CellMoments.hpp"
#include "../utils/Predicates3D.hpp"

namespace MadVoro
{
namespace Geometry
{
namespace face_stage_detail
{
    // The fixed scratch of the face loops: a face with more vertices is cleaned on the host
    using LoopScratch = FixedFaceScratch<64, 1>;

    // A raw face's other point in the output (after the gap)
    VOLT_INLINE_FUNCTION flat_index_t OutputIndex(const RawFacesView &raw, flat_index_t point)
    {
        return (point >= raw.gapBegin + raw.gapSize) ? point - raw.gapSize : point;
    }

    // The raw faces, where `elements` gives each array (from where a stage runs, or from the host)
    template<typename Elements>
    RawFacesView MakeView(const RawFaces &raw, const Elements &elements)
    {
        RawFacesView view;
        view.points = elements(*raw.points);
        view.vertices = elements(*raw.vertices);
        view.faceCell = elements(raw.faces->faceCell);
        view.faceOther = elements(raw.faces->faceOther);
        view.faceVertexOffsets = elements(raw.faces->faceVertexOffsets);
        view.faceVertices = elements(raw.faces->faceVertices);
        view.gapBegin = raw.gapBegin;
        view.gapSize = raw.gapSize;
        view.zeroAreaCutOnly = raw.zeroAreaCutOnly;
        return view;
    }

    // Each cell's faces of `out` (the faces between cells [0, cellCount) and other points), in increasing face order:
    // counts, a prefix sum, a fill, and a sort of each cell's faces (the fill order depends on the backend)
    void CellFaceLists(VOLT::Stage &stage, flat_index_t cellCount, FlatVoronoi &out)
    {
        const flat_index_t faceCount = out.FaceCount();
        const auto neighbor0 = stage.Read(out.faceNeighbor0);
        const auto neighbor1 = stage.Read(out.faceNeighbor1);
        out.cellFaceOffsets.assign(cellCount + 1, 0);
        {
            const auto counts = stage.Write(out.cellFaceOffsets);
            stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
                VOLT::AtomicAdd(&counts[neighbor0[f]], flat_index_t(1));
                if(neighbor1[f] < cellCount)
                    VOLT::AtomicAdd(&counts[neighbor1[f]], flat_index_t(1));
            });
        }
        const flat_index_t total = stage.ExclusiveScan(out.cellFaceOffsets);
        out.cellFaces.clear(); // filled anew below
        out.cellFaces.resize(total, VOLT::uninitialized);
        VOLT::vector<flat_index_t> cursor(cellCount, VOLT::uninitialized);
        const auto offsets = stage.Read(out.cellFaceOffsets);
        const auto cellFaces = stage.Write(out.cellFaces);
        const auto next = stage.Write(cursor);
        stage.For(cellCount, VOLT_LAMBDA(std::size_t c) { next[c] = offsets[c]; });
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            cellFaces[VOLT::AtomicFetchAdd(&next[neighbor0[f]], flat_index_t(1))] = f;
            if(neighbor1[f] < cellCount)
                cellFaces[VOLT::AtomicFetchAdd(&next[neighbor1[f]], flat_index_t(1))] = f;
        });
        stage.For(cellCount, VOLT_LAMBDA(std::size_t c) {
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
    }
} // namespace face_stage_detail

FaceStageReport FaceStage::Finish(const RawFaces &raw, const VOLT::vector<std::uint8_t> &looseAreaCut, FlatVoronoi &out)
{
    using face_stage_detail::LoopScratch;
    const flat_index_t cellCount = raw.cellCount;
    const flat_index_t faceCount = raw.faces->FaceCount();
    const flat_index_t rawVertexCount = raw.faces->faceVertices.size();
    out.ResizeCellsAndTetras(cellCount, raw.vertices->size());
    out.vertices = *raw.vertices;
    out.cellOrder.assign(raw.order->begin(), raw.order->end());

    // Single-pass zero-scratch Backend::Serial path: bit-exact with the multi-pass VOLT::Stage path
    if(VOLT::detail::Effective("madvoro.geometry.faces", false).backend == VOLT::Backend::Serial)
    {
        this->Release();
        const RawFacesView hostView = face_stage_detail::MakeView(raw, [](const auto &values) { return values.data(); });
        const std::uint8_t *hostLoose = looseAreaCut.data();
        const VOLT::vector<std::uint8_t> *required = raw.requiredFaces;

        out.faceNeighbor0.clear();
        out.faceNeighbor1.clear();
        out.faceArea.clear();
        out.faceCM.clear();
        out.faceVertexOffsets.clear();
        out.faceVertices.clear();
        out.faceNeighbor0.reserve(faceCount);
        out.faceNeighbor1.reserve(faceCount);
        out.faceArea.reserve(faceCount);
        out.faceCM.reserve(faceCount);
        out.faceVertexOffsets.reserve(faceCount + 1);
        out.faceVertices.reserve(rawVertexCount);
        out.cellFaceOffsets.assign(cellCount + 1, 0);
        flat_index_t *cellOffsets = out.cellFaceOffsets.data();

        SizedFaceScratch &scratch = ThreadFaceScratch();
        std::vector<flat_index_t> faceBuf(64);
        std::size_t droppedCount = 0;

        for(flat_index_t f = 0; f < faceCount; ++f)
        {
            const flat_index_t loopSize = hostView.faceVertexOffsets[f + 1] - hostView.faceVertexOffsets[f];
            if(loopSize > faceBuf.size())
            {
                faceBuf.resize(loopSize);
            }
            flat_index_t faceSize = 0;
            double area = 0.0;
            FlatPoint cm{0.0, 0.0, 0.0};
            const RawFaceResult res = FinishRawFace(hostView, f, hostLoose, scratch.View(loopSize, 0), faceBuf.data(), faceSize, area, cm);
            if(res == RawFaceResult::Dropped)
            {
                if(required != nullptr and f < required->size() and (*required)[f] != 0)
                {
                    return FaceStageReport{RawFaceResult::RequiredFaceDropped, hostView.faceCell[f], hostView.faceOther[f], droppedCount};
                }
                ++droppedCount;
                continue;
            }
            if(res != RawFaceResult::Kept)
            {
                return FaceStageReport{res, hostView.faceCell[f], hostView.faceOther[f], droppedCount};
            }
            const flat_index_t n0 = hostView.faceCell[f];
            const flat_index_t n1 = face_stage_detail::OutputIndex(hostView, hostView.faceOther[f]);
            out.faceNeighbor0.push_back(n0);
            out.faceNeighbor1.push_back(n1);
            out.faceArea.push_back(area);
            out.faceCM.push_back(cm);
            const flat_index_t oldVerts = out.faceVertices.size();
            out.faceVertexOffsets.push_back(oldVerts);
            out.faceVertices.resize(oldVerts + faceSize, VOLT::uninitialized);
            std::memcpy(out.faceVertices.data() + oldVerts, faceBuf.data(), faceSize * sizeof(flat_index_t));
            ++cellOffsets[n0 + 1];
            if(n1 < cellCount)
            {
                ++cellOffsets[n1 + 1];
            }
        }
        out.faceVertexOffsets.push_back(out.faceVertices.size());

        for(flat_index_t c = 0; c < cellCount; ++c)
        {
            cellOffsets[c + 1] += cellOffsets[c];
        }
        const flat_index_t totalCellFaces = cellOffsets[cellCount];
        out.cellFaces.clear();
        out.cellFaces.resize(totalCellFaces, VOLT::uninitialized);
        std::vector<flat_index_t> cursor(cellOffsets, cellOffsets + cellCount);
        flat_index_t *cellFaces = out.cellFaces.data();
        const flat_index_t keptCount = out.FaceCount();
        const flat_index_t *neighbor0 = out.faceNeighbor0.data();
        const flat_index_t *neighbor1 = out.faceNeighbor1.data();
        // Increasing f guarantees each cell's face list is already in strictly increasing face order (no sort needed)
        for(flat_index_t f = 0; f < keptCount; ++f)
        {
            const flat_index_t n0 = neighbor0[f];
            const flat_index_t n1 = neighbor1[f];
            cellFaces[cursor[n0]++] = f;
            if(n1 < cellCount)
            {
                cellFaces[cursor[n1]++] = f;
            }
        }

        ComputeCellMoments(*raw.points, out);
        FaceStageReport done;
        done.droppedFaces = droppedCount;
        return done;
    }

    // Each face cleaned into its raw slot of `cleaned_`
    VOLT::Stage stage("madvoro.geometry.faces");
    for(VOLT::vector<flat_index_t> *values : {&this->sizes_, &this->faceIndex_, &this->vertexIndex_})
    {
        values->clear();
        values->resize(faceCount, VOLT::uninitialized);
    }
    this->results_.clear();
    this->results_.resize(faceCount, VOLT::uninitialized);
    this->cleaned_.clear();
    this->cleaned_.resize(rawVertexCount, VOLT::uninitialized);
    this->areas_.clear();
    this->areas_.resize(faceCount, VOLT::uninitialized);
    this->cms_.clear();
    this->cms_.resize(faceCount, VOLT::uninitialized);
    const RawFacesView view = face_stage_detail::MakeView(raw, [&stage](const auto &values) { return stage.Read(values).data(); });
    const auto loose = stage.Read(looseAreaCut);
    {
        const auto results = stage.Write(this->results_);
        const auto sizes = stage.Write(this->sizes_);
        const auto cleaned = stage.Write(this->cleaned_);
        const auto areas = stage.Write(this->areas_);
        const auto cms = stage.Write(this->cms_);
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            LoopScratch scratch;
            results[f] = FinishRawFace(view, f, loose.data(), scratch.View(), cleaned.data() + view.faceVertexOffsets[f], sizes[f], areas[f], cms[f]);
        });
    }

    // The faces too large for the loop's scratch, on the host with a scratch sized for them; then the earliest failure
    // in the raw order decides
    std::vector<flat_index_t> overflow;
    {
        const VOLT::vector<RawFaceResult> &results = this->results_;
        for(flat_index_t f = 0; f < faceCount; ++f)
            if(results[f] == RawFaceResult::ScratchOverflow)
                overflow.push_back(f);
    }
    if(not overflow.empty())
    {
        const RawFacesView hostView = face_stage_detail::MakeView(raw, [](const auto &values) { return values.data(); });
        flat_index_t capacity = 0;
        for(const flat_index_t f : overflow)
            capacity = VOLT::Max(capacity, hostView.faceVertexOffsets[f + 1] - hostView.faceVertexOffsets[f]);
        VOLT::vector<RawFaceResult> &results = this->results_;
        VOLT::vector<flat_index_t> &sizes = this->sizes_;
        flat_index_t *cleaned = this->cleaned_.data();
        VOLT::vector<double> &areas = this->areas_;
        VOLT::vector<FlatPoint> &cms = this->cms_;
        const std::uint8_t *hostLoose = looseAreaCut.data();
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t f = overflow[k];
            results[f] = FinishRawFace(hostView, f, hostLoose, ThreadFaceScratch().View(capacity, 0), cleaned + hostView.faceVertexOffsets[f], sizes[f], areas[f], cms[f]);
        });
    }
    std::size_t droppedCount = 0;
    {
        const VOLT::vector<RawFaceResult> &results = this->results_;
        const VOLT::vector<std::uint8_t> *required = raw.requiredFaces;
        for(flat_index_t f = 0; f < faceCount; ++f)
        {
            if(results[f] == RawFaceResult::Dropped)
            {
                if(required != nullptr and f < required->size() and (*required)[f] != 0)
                {
                    return FaceStageReport{RawFaceResult::RequiredFaceDropped, raw.faces->faceCell[f], raw.faces->faceOther[f], droppedCount};
                }
                ++droppedCount;
            }
            else if(results[f] != RawFaceResult::Kept)
            {
                return FaceStageReport{results[f], raw.faces->faceCell[f], raw.faces->faceOther[f], droppedCount};
            }
        }
    }

    // The kept faces, numbered in the raw order
    {
        const auto results = stage.Read(this->results_);
        const auto sizes = stage.Read(this->sizes_);
        const auto faceIndex = stage.Write(this->faceIndex_);
        const auto vertexIndex = stage.Write(this->vertexIndex_);
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            const bool kept = (results[f] == RawFaceResult::Kept);
            faceIndex[f] = kept ? 1 : 0;
            vertexIndex[f] = kept ? sizes[f] : 0;
        });
    }
    const flat_index_t keptCount = stage.ExclusiveScan(this->faceIndex_);
    const flat_index_t keptVertices = stage.ExclusiveScan(this->vertexIndex_);
    out.ResizeFaces(keptCount);
    out.faceVertices.clear(); // filled anew below
    out.faceVertices.resize(keptVertices, VOLT::uninitialized);
    out.faceVertexOffsets[keptCount] = keptVertices;
    {
        const auto results = stage.Read(this->results_);
        const auto sizes = stage.Read(this->sizes_);
        const auto cleaned = stage.Read(this->cleaned_);
        const auto areas = stage.Read(this->areas_);
        const auto cms = stage.Read(this->cms_);
        const auto faceIndex = stage.Read(this->faceIndex_);
        const auto vertexIndex = stage.Read(this->vertexIndex_);
        const auto neighbor0 = stage.Write(out.faceNeighbor0);
        const auto neighbor1 = stage.Write(out.faceNeighbor1);
        const auto faceArea = stage.Write(out.faceArea);
        const auto faceCM = stage.Write(out.faceCM);
        const auto vertexOffsets = stage.Write(out.faceVertexOffsets);
        const auto faceVertices = stage.Write(out.faceVertices);
        stage.For(faceCount, VOLT_LAMBDA(std::size_t f) {
            if(results[f] != RawFaceResult::Kept)
                return;
            const flat_index_t face = faceIndex[f];
            neighbor0[face] = view.faceCell[f];
            neighbor1[face] = face_stage_detail::OutputIndex(view, view.faceOther[f]);
            faceArea[face] = areas[f];
            faceCM[face] = cms[f];
            vertexOffsets[face] = vertexIndex[f];
            for(flat_index_t k = 0; k < sizes[f]; ++k)
                faceVertices[vertexIndex[f] + k] = cleaned[view.faceVertexOffsets[f] + k];
        });
    }
    face_stage_detail::CellFaceLists(stage, cellCount, out);
    ComputeCellMoments(*raw.points, out);
    FaceStageReport done;
    done.droppedFaces = droppedCount;
    return done;
}

void ComputeCellMoments(const VOLT::vector<FlatPoint> &points, FlatVoronoi &out)
{
    const flat_index_t cells = out.CellCount();
    // In build order, so that neighboring cells (and the vertices they share) are visited together
    const bool ordered = out.cellOrder.size() == cells;
    // Every cell's moments and status are written anew
    out.cellVolume.clear();
    out.cellVolume.resize(cells, VOLT::uninitialized);
    out.cellCM.clear();
    out.cellCM.resize(cells, VOLT::uninitialized);
    out.cellStatus.clear();
    out.cellStatus.resize(cells, VOLT::uninitialized);
    if(VOLT::detail::Effective("madvoro.geometry.moments", false).backend == VOLT::Backend::Serial)
    {
        const ConstFlatVoronoiView view = std::as_const(out).View();
        const FlatPoint *generators = points.data();
        const flat_index_t *order = ordered ? out.cellOrder.data() : nullptr;
        double *volume = out.cellVolume.data();
        FlatPoint *cm = out.cellCM.data();
        GeometryStatus *status = out.cellStatus.data();
        const auto exactVolume = [](const FlatPoint &p0, const FlatPoint &p1, const FlatPoint &p2, const FlatPoint &p3, double &tetraVolume) {
            tetraVolume = std::abs(orient3d(std::array<FlatPoint, 4>{{p0, p1, p2, p3}})) / 6.0;
            return GeometryStatus::Ok;
        };
        for(flat_index_t i = 0; i < cells; ++i)
        {
            const flat_index_t c = ordered ? order[i] : i;
            GeometryStatus st = CellMoments(c, generators[c], view, CertifiedTetraVolume{}, volume[c], cm[c]);
            if(st == GeometryStatus::NeedsHost)
            {
                st = CellMoments(c, generators[c], view, exactVolume, volume[c], cm[c]);
            }
            status[c] = st;
        }
        return;
    }
    {
        VOLT::Stage stage("madvoro.geometry.moments");
        const auto generators = stage.Read(points);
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
            status[c] = CellMoments(c, generators[c], view, CertifiedTetraVolume{}, volume[c], cm[c]);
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
    const ConstFlatVoronoiView view = std::as_const(out).View();
    VOLT::vector<GeometryStatus> &statusHost = out.cellStatus;
    VOLT::vector<double> &volumeHost = out.cellVolume;
    VOLT::vector<FlatPoint> &cmHost = out.cellCM;
    const auto exactVolume = [](const FlatPoint &p0, const FlatPoint &p1, const FlatPoint &p2, const FlatPoint &p3, double &tetraVolume) {
        tetraVolume = std::abs(orient3d(std::array<FlatPoint, 4>{{p0, p1, p2, p3}})) / 6.0;
        return GeometryStatus::Ok;
    };
    for(flat_index_t c : uncertain)
        statusHost[c] = CellMoments(c, points[c], view, exactVolume, volumeHost[c], cmHost[c]);
}
} // namespace Geometry
} // namespace MadVoro
