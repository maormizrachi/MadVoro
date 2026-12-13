/*! \file ClipExecutor.cpp
  \brief The cell clipping loops (see ClipExecutor.hpp).
*/
#include "ClipExecutor.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "VOLT/VOLT.hpp"

namespace MadVoro
{
namespace Geometry
{
namespace clip_executor_detail
{
    // A face with more vertices than this scratch has its cell's raw faces built on the host
    using LoopFaceScratch = FixedClipFaceScratch<64>;
    // ... where a face has at most every vertex of its cell
    using HostFaceScratch = FixedClipFaceScratch<CLIP_MAX_VERTICES>;

    // A vector's elements where `stage` runs: the loops write a vector, and read a const one
    struct LoopElements
    {
        VOLT::Stage &stage;

        template<typename T>
        T *operator()(VOLT::vector<T> &values) const
        {
            return this->stage.Write(values).data();
        }

        template<typename T>
        const T *operator()(const VOLT::vector<T> &values) const
        {
            return this->stage.Read(values).data();
        }
    };

    // A vector's elements where `stage` runs, or on the host (no stage), for loops that write none of them (the view's
    // pointers are writable for the clipping loops; reading leaves the other side's copy current)
    struct ReadElements
    {
        VOLT::Stage *stage = nullptr;

        template<typename T>
        T *operator()(const VOLT::vector<T> &values) const
        {
            return const_cast<T *>((this->stage != nullptr) ? this->stage->Read(values).data() : values.data());
        }
    };

    ClipGridView GridView(const ClipGrid &grid, const ReadElements &elements)
    {
        ClipGridView view;
        view.cellStart = elements(grid.cellStart);
        view.points = elements(grid.points);
        view.low = grid.low;
        view.size = grid.size;
        for(int a = 0; a < 3; ++a)
        {
            view.dims[a] = grid.dims[a];
        }
        return view;
    }

    // The cells in `cells`, again from the start, clipped by every point in expansions
    void ClipWithExpansions(VOLT::Stage &stage, const ClipCellsView &view, const ClipGridView &all, const std::vector<flat_index_t> &cells)
    {
        const VOLT::vector<flat_index_t> list(cells.begin(), cells.end());
        const auto resolve = stage.Read(list);
        stage.For(list.size(), VOLT_LAMBDA(std::size_t i) {
            StartClipCell<CLIP_EXPANSIONS>(view, resolve[i]);
            UpdateClipCell<CLIP_EXPANSIONS>(view, resolve[i], all, nullptr, 0);
        });
    }

    // Writes packed cells (one cell after another, as ClipCellArrays::Resize(cells.size()) holds them) into the cells' arrays
    void ScatterCells(VOLT::Stage &stage, const ClipCellsView &view, const ClipCellArrays &packed, const std::vector<flat_index_t> &cells)
    {
        const VOLT::vector<flat_index_t> list(cells.begin(), cells.end());
        const auto resolve = stage.Read(list);
        const auto planes = stage.Read(packed.planes);
        const auto planeCount = stage.Read(packed.planeCount);
        const auto triangles = stage.Read(packed.triangles);
        const auto vertices = stage.Read(packed.vertices);
        const auto triangleCount = stage.Read(packed.triangleCount);
        const auto radius2 = stage.Read(packed.radius2);
        const auto known = stage.Read(packed.known);
        const auto status = stage.Read(packed.status);
        stage.For(list.size(), VOLT_LAMBDA(std::size_t i) {
            const flat_index_t c = resolve[i];
            for(int k = 0; k < CLIP_MAX_PLANES; ++k)
                view.planes[c * CLIP_MAX_PLANES + k] = planes[i * CLIP_MAX_PLANES + k];
            for(int k = 0; k < CLIP_MAX_VERTICES; ++k)
            {
                view.triangles[c * CLIP_MAX_VERTICES + k] = triangles[i * CLIP_MAX_VERTICES + k];
                view.vertices[c * CLIP_MAX_VERTICES + k] = vertices[i * CLIP_MAX_VERTICES + k];
            }
            view.planeCount[c] = planeCount[i];
            view.triangleCount[c] = triangleCount[i];
            view.radius2[c] = radius2[i];
            view.known[c] = known[i];
            view.status[c] = status[i];
        });
    }

    // Each cell's raw faces and their vertices, counted, the cells in `order`
    void CountRawFaces(VOLT::Stage &stage, const ClipCellsView &view, const VOLT::vector<flat_index_t> &order, const VOLT::vector<flat_index_t> &firstVertex, const ClipMirrorsView &mirrors, VOLT::vector<ClipFinishError> &errors, VOLT::vector<flat_index_t> &faces, VOLT::vector<flat_index_t> &vertices)
    {
        const auto cells = stage.Read(order);
        const auto first = stage.Read(firstVertex);
        const auto failed = stage.Write(errors);
        const auto faceCount = stage.Write(faces);
        const auto vertexCount = stage.Write(vertices);
        stage.For(cells.size(), VOLT_LAMBDA(std::size_t i) {
            const flat_index_t c = cells[i];
            LoopFaceScratch scratch;
            RawFaceCountSink sink;
            failed[i] = BuildClipCellRawFaces(view, c, first[c], mirrors, scratch.View(), sink);
            faceCount[i] = sink.faces;
            vertexCount[i] = sink.vertices;
        });
    }

    // The same raw faces, written from each cell's first face and vertex (but the cells of `skip`)
    void FillRawFaces(VOLT::Stage &stage, const ClipCellsView &view, const VOLT::vector<flat_index_t> &order, const VOLT::vector<flat_index_t> &firstVertex, const ClipMirrorsView &mirrors, const VOLT::vector<std::uint8_t> &skip, const VOLT::vector<flat_index_t> &faces, const VOLT::vector<flat_index_t> &vertices, const RawFaceFillSink &into)
    {
        const auto cells = stage.Read(order);
        const auto first = stage.Read(firstVertex);
        const auto skipped = stage.Read(skip);
        const auto firstFace = stage.Read(faces);
        const auto firstFaceVertex = stage.Read(vertices);
        stage.For(cells.size(), VOLT_LAMBDA(std::size_t i) {
            if(skipped[i] != 0)
                return;
            LoopFaceScratch scratch;
            RawFaceFillSink sink = into;
            sink.face = firstFace[i];
            sink.vertex = firstFaceVertex[i];
            BuildClipCellRawFaces(view, cells[i], first[cells[i]], mirrors, scratch.View(), sink);
        });
    }
} // namespace clip_executor_detail

ClipGrid MakeClipGrid(const VOLT::vector<FlatPoint> &points, flat_index_t first, flat_index_t last, const std::vector<std::uint8_t> &skip)
{
    ClipGrid grid;
    std::vector<flat_index_t> indices;
    indices.reserve(last - first);
    for(flat_index_t i = first; i < last; ++i)
    {
        if(skip[i] == 0)
        {
            indices.push_back(i);
        }
    }
    const flat_index_t count = indices.size();
    if(count == 0)
    {
        return grid;
    }
    FlatPoint low = points[indices[0]], high = points[indices[0]];
    for(const flat_index_t i : indices)
    {
        low = FlatPoint{std::min(low.x, points[i].x), std::min(low.y, points[i].y), std::min(low.z, points[i].z)};
        high = FlatPoint{std::max(high.x, points[i].x), std::max(high.y, points[i].y), std::max(high.z, points[i].z)};
    }
    const FlatPoint width = high - low;
    const double extent = std::max({width.x, width.y, width.z});
    const double floor = (extent > 0) ? 1e-6 * extent : 1.0;
    const double volume = std::max(width.x, floor) * std::max(width.y, floor) * std::max(width.z, floor);
    grid.size = std::cbrt(2.0 * volume / static_cast<double>(count));
    if(not (grid.size > 0))
    {
        grid.size = 1.0;
    }
    grid.low = low;
    const double widths[3] = {width.x, width.y, width.z};
    flat_index_t cells = 1;
    for(int a = 0; a < 3; ++a)
    {
        grid.dims[a] = static_cast<int>(std::min(1024.0, std::floor(widths[a] / grid.size) + 1));
        cells *= static_cast<flat_index_t>(grid.dims[a]);
    }
    const auto cellOf = [&grid](const FlatPoint &p)
    {
        const double coordinates[3] = {p.x - grid.low.x, p.y - grid.low.y, p.z - grid.low.z};
        int g[3];
        for(int a = 0; a < 3; ++a)
        {
            g[a] = std::clamp(static_cast<int>(coordinates[a] / grid.size), 0, grid.dims[a] - 1);
        }
        return (static_cast<flat_index_t>(g[0]) * grid.dims[1] + g[1]) * grid.dims[2] + g[2];
    };
    grid.cellStart.assign(cells + 1, 0);
    std::vector<flat_index_t> cellOfPoint(count);
    for(flat_index_t i = 0; i < count; ++i)
    {
        cellOfPoint[i] = cellOf(points[indices[i]]);
        ++grid.cellStart[cellOfPoint[i] + 1];
    }
    for(flat_index_t c = 0; c < cells; ++c)
    {
        grid.cellStart[c + 1] += grid.cellStart[c];
    }
    grid.points.resize(count, VOLT::uninitialized);
    std::vector<flat_index_t> next(grid.cellStart.begin(), grid.cellStart.end() - 1);
    for(flat_index_t i = 0; i < count; ++i)
    {
        grid.points[next[cellOfPoint[i]]++] = indices[i];
    }
    return grid;
}

void ClipCellArrays::Resize(flat_index_t cellCount)
{
    const auto fresh = [](auto &values, std::size_t size) {
        values.clear();
        values.resize(size, VOLT::uninitialized);
    };
    fresh(this->planes, cellCount * CLIP_MAX_PLANES);
    fresh(this->planeCount, cellCount);
    fresh(this->triangles, cellCount * CLIP_MAX_VERTICES);
    fresh(this->vertices, cellCount * CLIP_MAX_VERTICES);
    fresh(this->triangleCount, cellCount);
    fresh(this->radius2, cellCount);
    fresh(this->known, cellCount);
    fresh(this->status, cellCount);
}

void ClipExecutor::Reset(const VOLT::vector<FlatPoint> &points, flat_index_t cellCount, const FlatPoint &cubeLow, const FlatPoint &cubeHigh, const ClipWalls &walls)
{
    this->points_ = &points;
    this->cellCount_ = cellCount;
    this->cubeLow_ = cubeLow;
    this->cubeHigh_ = cubeHigh;
    this->walls_ = walls;
    this->cells_.Resize(cellCount);
    VOLT::Stage stage("madvoro.build.clipping");
    const ClipCellsView cells = this->CellsView(clip_executor_detail::LoopElements{stage});
    stage.For(cellCount, VOLT_LAMBDA(std::size_t c) { StartClipCell<CLIP_FLOATING>(cells, c); });
}

std::vector<flat_index_t> ClipExecutor::Undecided(void) const
{
    std::vector<flat_index_t> undecided;
    const VOLT::vector<ClipStatus> &status = this->cells_.status;
    for(flat_index_t c = 0; c < this->cellCount_; ++c)
    {
        if(status[c] == ClipStatus::NeedsHost or status[c] == ClipStatus::NeedsHostVertex)
        {
            undecided.push_back(c);
        }
    }
    return undecided;
}

void ClipExecutor::Update(const ClipGrid &all, const ClipGrid *added, flat_index_t firstNew)
{
    using clip_executor_detail::ReadElements;
    {
        VOLT::Stage stage("madvoro.build.clipping");
        const ClipCellsView cells = this->CellsView(clip_executor_detail::LoopElements{stage});
        const ClipGridView allView = clip_executor_detail::GridView(all, ReadElements{&stage});
        const bool hasAdded = (added != nullptr);
        const ClipGridView addedView = hasAdded ? clip_executor_detail::GridView(*added, ReadElements{&stage}) : ClipGridView();
        stage.For(this->cellCount_, VOLT_LAMBDA(std::size_t c) {
            UpdateClipCell<CLIP_FLOATING>(cells, c, allView, hasAdded ? &addedView : nullptr, firstNew);
        });
    }
    // The cells floating point and double-double could not decide, again in expansions
    std::vector<flat_index_t> undecided = this->Undecided();
    this->resolvedWithExpansions_ = undecided.size();
    if(not undecided.empty())
    {
        VOLT::Stage stage("madvoro.build.clipping");
        const ClipCellsView cells = this->CellsView(clip_executor_detail::LoopElements{stage});
        clip_executor_detail::ClipWithExpansions(stage, cells, clip_executor_detail::GridView(all, ReadElements{&stage}), undecided);
        undecided = this->Undecided();
    }
    // ... and those expansions could not decide (or that do not fit them), exactly on the host
    const VOLT::vector<ClipStatus> &status = this->cells_.status;
    this->resolved_ = undecided.size();
    this->resolvedVertex_ = std::count_if(undecided.begin(), undecided.end(), [&status](flat_index_t c) { return status[c] == ClipStatus::NeedsHostVertex; });
    if(not undecided.empty())
    {
        this->ResolveOnHost(all, undecided);
    }
}

void ClipExecutor::ResolveOnHost(const ClipGrid &all, const std::vector<flat_index_t> &cells)
{
    // Each cell again from the start, by every point, side by side in packed arrays (so that only they cross between
    // the host and the device)
    ClipCellArrays packed;
    packed.Resize(cells.size());
    ClipCellsView packedView;
    packedView.points = this->points_->data();
    packedView.cellCount = 1;
    packedView.cubeLow = this->cubeLow_;
    packedView.cubeHigh = this->cubeHigh_;
    packedView.walls = this->walls_;
    packedView.planes = packed.planes.data();
    packedView.planeCount = packed.planeCount.data();
    packedView.triangles = packed.triangles.data();
    packedView.vertices = packed.vertices.data();
    packedView.triangleCount = packed.triangleCount.data();
    packedView.radius2 = packed.radius2.data();
    packedView.known = packed.known.data();
    packedView.status = packed.status.data();
    const ClipGridView allView = clip_executor_detail::GridView(all, clip_executor_detail::ReadElements{});
    VOLT::HostParallelFor("madvoro.build.clipping", cells.size(), [&](std::size_t i) {
        ClipCellsView cell = packedView;
        cell.firstCell = cells[i];
        cell.planes += i * CLIP_MAX_PLANES;
        cell.planeCount += i;
        cell.triangles += i * CLIP_MAX_VERTICES;
        cell.vertices += i * CLIP_MAX_VERTICES;
        cell.triangleCount += i;
        cell.radius2 += i;
        cell.known += i;
        cell.status += i;
        StartClipCell<CLIP_EXACT>(cell, cells[i]);
        UpdateClipCell<CLIP_EXACT>(cell, cells[i], allView, nullptr, 0);
    });
    VOLT::Stage stage("madvoro.build.clipping");
    clip_executor_detail::ScatterCells(stage, this->CellsView(clip_executor_detail::LoopElements{stage}), packed, cells);
}

void ClipExecutor::Radii(std::vector<std::uint8_t> &vertexCounts, std::vector<double> &radius2) const
{
    const VOLT::vector<std::uint8_t> &counts = this->cells_.triangleCount;
    const VOLT::vector<double> &distances = this->cells_.radius2;
    vertexCounts.assign(counts.begin(), counts.begin() + this->cellCount_);
    radius2.assign(distances.begin(), distances.begin() + this->cellCount_);
}

void ClipExecutor::Vertices(const std::vector<flat_index_t> &cellList, const std::vector<flat_index_t> &offsets, std::vector<FlatPoint> &positions)
{
    positions.resize(offsets.back());
    if(cellList.empty())
    {
        return;
    }
    VOLT::Stage stage("madvoro.build.clipping");
    const ClipCellsView cells = this->CellsView(clip_executor_detail::ReadElements{&stage});
    const VOLT::vector<flat_index_t> listed(cellList.begin(), cellList.end()), starts(offsets.begin(), offsets.end());
    VOLT::vector<FlatPoint> found(positions.size(), VOLT::uninitialized);
    const auto list = stage.Read(listed);
    const auto from = stage.Read(starts);
    const auto into = stage.Write(found);
    stage.For(listed.size(), VOLT_LAMBDA(std::size_t k) {
        const flat_index_t c = list[k];
        for(flat_index_t t = 0; t < from[k + 1] - from[k]; ++t)
            into[from[k] + t] = cells.vertices[c * CLIP_MAX_VERTICES + t] + cells.points[c];
    });
    const VOLT::vector<FlatPoint> &result = found;
    std::copy(result.begin(), result.end(), positions.begin());
}

ClipFinishReport ClipExecutor::Finish(const std::vector<flat_index_t> &order, const VOLT::vector<flat_index_t> &mirrorOf, RawFaces &raw)
{
    using clip_executor_detail::ReadElements;
    const flat_index_t cellCount = this->cellCount_;
    raw = RawFaces();
    raw.points = this->points_;
    raw.vertices = &this->tessellationVertices_;
    raw.faces = &this->raw_;
    raw.order = &order;
    raw.cellCount = cellCount;
    this->tessellationVertices_.clear();
    for(VOLT::vector<flat_index_t> *values : {&this->raw_.faceCell, &this->raw_.faceOther, &this->raw_.faceVertexOffsets, &this->raw_.faceVertices})
    {
        values->clear();
    }
    if(cellCount == 0)
    {
        this->raw_.faceVertexOffsets.assign(1, 0);
        return ClipFinishReport();
    }
    VOLT::Stage stage("madvoro.geometry.faces");
    const ClipCellsView cells = this->CellsView(ReadElements{&stage});

    // Whether each cell clipped and stays inside the cube
    {
        VOLT::vector<ClipFinishError> errors(cellCount, VOLT::uninitialized);
        const auto failed = stage.Write(errors);
        stage.For(cellCount, VOLT_LAMBDA(std::size_t c) { failed[c] = CheckClipCell(cells, c); });
        const VOLT::vector<ClipFinishError> &checked = errors;
        for(flat_index_t c = 0; c < cellCount; ++c)
        {
            if(checked[c] != ClipFinishError::None)
            {
                return ClipFinishReport{checked[c], c};
            }
        }
    }

    // The vertices, each cell's from its first: those floating point cannot place, on the host
    VOLT::vector<flat_index_t> firstVertex(cellCount, VOLT::uninitialized);
    {
        const auto first = stage.Write(firstVertex);
        stage.For(cellCount, VOLT_LAMBDA(std::size_t c) { first[c] = cells.triangleCount[c]; });
    }
    const flat_index_t vertexCount = stage.ExclusiveScan(firstVertex);
    this->tessellationVertices_.resize(vertexCount, VOLT::uninitialized);
    VOLT::vector<std::uint8_t> inexact(vertexCount, VOLT::uninitialized);
    {
        const auto first = stage.Read(firstVertex);
        const auto positions = stage.Write(this->tessellationVertices_);
        const auto unplaced = stage.Write(inexact);
        stage.For(cellCount, VOLT_LAMBDA(std::size_t c) {
            for(int t = 0; t < cells.triangleCount[c]; ++t)
                unplaced[first[c] + t] = ClipVertexPosition<false>(cells, c, t, positions[first[c] + t]) ? 0 : 1;
        });
        const flat_index_t unplacedCount = stage.Sum<flat_index_t>(vertexCount, VOLT_LAMBDA(std::size_t v) { return flat_index_t(unplaced[v]); });
        if(unplacedCount > 0)
        {
            const ClipCellsView hostCells = this->CellsView(ReadElements{}, false);
            const VOLT::vector<std::uint8_t> &flags = inexact;
            const VOLT::vector<flat_index_t> &firsts = firstVertex;
            VOLT::vector<FlatPoint> &placed = this->tessellationVertices_;
            for(flat_index_t c = 0; c < cellCount; ++c)
            {
                for(int t = 0; t < hostCells.triangleCount[c]; ++t)
                {
                    if(flags[firsts[c] + t] != 0)
                    {
                        ClipVertexPosition<true>(hostCells, c, t, placed[firsts[c] + t]);
                    }
                }
            }
        }
    }

    // The raw faces, counted, then written; a cell with a face too large for the loops' scratch on the host
    ClipMirrorsView mirrors;
    mirrors.mirrorOf = stage.Read(mirrorOf).data();
    mirrors.wallCount = this->walls_.count;
    const VOLT::vector<flat_index_t> cellOrder(order.begin(), order.end());
    VOLT::vector<ClipFinishError> errors(cellCount, VOLT::uninitialized);
    VOLT::vector<flat_index_t> faceOffsets(cellCount, VOLT::uninitialized), vertexOffsets(cellCount, VOLT::uninitialized);
    clip_executor_detail::CountRawFaces(stage, cells, cellOrder, firstVertex, mirrors, errors, faceOffsets, vertexOffsets);
    std::vector<flat_index_t> overflow;
    {
        const VOLT::vector<ClipFinishError> &counted = errors;
        for(flat_index_t i = 0; i < cellCount; ++i)
            if(counted[i] == ClipFinishError::ScratchOverflow)
                overflow.push_back(i);
    }
    // (on the host: the cells but their vertices, which the raw faces do not use, and the mirrors)
    const auto hostCells = [this]() { return this->CellsView(ReadElements{}, false); };
    ClipMirrorsView hostMirrors = mirrors;
    hostMirrors.mirrorOf = mirrorOf.data();
    if(not overflow.empty())
    {
        const ClipCellsView host = hostCells();
        const flat_index_t *hostFirstVertex = std::as_const(firstVertex).data();
        VOLT::vector<ClipFinishError> &counted = errors;
        VOLT::vector<flat_index_t> &faces = faceOffsets;
        VOLT::vector<flat_index_t> &vertices = vertexOffsets;
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t i = overflow[k];
            clip_executor_detail::HostFaceScratch scratch;
            RawFaceCountSink sink;
            counted[i] = BuildClipCellRawFaces(host, order[i], hostFirstVertex[order[i]], hostMirrors, scratch.View(), sink);
            faces[i] = sink.faces;
            vertices[i] = sink.vertices;
        });
    }
    {
        const VOLT::vector<ClipFinishError> &counted = errors;
        for(flat_index_t i = 0; i < cellCount; ++i)
        {
            if(counted[i] != ClipFinishError::None)
            {
                return ClipFinishReport{counted[i], order[i]};
            }
        }
    }
    const flat_index_t faceCount = stage.ExclusiveScan(faceOffsets);
    const flat_index_t faceVertexCount = stage.ExclusiveScan(vertexOffsets);
    this->raw_.faceCell.resize(faceCount, VOLT::uninitialized);
    this->raw_.faceOther.resize(faceCount, VOLT::uninitialized);
    this->raw_.faceVertices.resize(faceVertexCount, VOLT::uninitialized);
    this->raw_.faceVertexOffsets.resize(faceCount + 1, VOLT::uninitialized);
    // (the last offset; the fill writes the others)
    stage.Fill(this->raw_.faceVertexOffsets, faceVertexCount);
    VOLT::vector<std::uint8_t> skip(cellCount, 0);
    for(const flat_index_t i : overflow)
        skip[i] = 1;
    RawFaceFillSink loopSink{stage.Write(this->raw_.faceCell).data(), stage.Write(this->raw_.faceOther).data(), stage.Write(this->raw_.faceVertexOffsets).data(), stage.Write(this->raw_.faceVertices).data()};
    clip_executor_detail::FillRawFaces(stage, cells, cellOrder, firstVertex, mirrors, skip, faceOffsets, vertexOffsets, loopSink);
    if(not overflow.empty())
    {
        const ClipCellsView host = hostCells();
        const flat_index_t *hostFirstVertex = std::as_const(firstVertex).data();
        const VOLT::vector<flat_index_t> &faces = faceOffsets;
        const VOLT::vector<flat_index_t> &vertices = vertexOffsets;
        const RawFaceFillSink hostSink{this->raw_.faceCell.data(), this->raw_.faceOther.data(), this->raw_.faceVertexOffsets.data(), this->raw_.faceVertices.data()};
        VOLT::HostParallelFor("madvoro.geometry.faces", overflow.size(), [&](std::size_t k) {
            const flat_index_t i = overflow[k];
            clip_executor_detail::HostFaceScratch scratch;
            RawFaceFillSink sink = hostSink;
            sink.face = faces[i];
            sink.vertex = vertices[i];
            BuildClipCellRawFaces(host, order[i], hostFirstVertex[order[i]], hostMirrors, scratch.View(), sink);
        });
    }
    return ClipFinishReport();
}
} // namespace Geometry
} // namespace MadVoro
