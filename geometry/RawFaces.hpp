// A local builder's faces before the shared stage cleans them: each face once, with its cell, its other point and its vertex loop
#ifndef MADVORO_GEOMETRY_RAW_FACES_HPP
#define MADVORO_GEOMETRY_RAW_FACES_HPP

#include <cstddef>
#include <vector>

#include "VOLT/Vector.hpp"
#include "FlatMesh.hpp"
#include "kernels/FaceBuild.hpp"

namespace MadVoro
{
namespace Geometry
{

//! \brief The raw faces' arrays: the faces of each cell are together, the cells in their build order
struct RawFaceArrays
{
    VOLT::vector<flat_index_t> faceCell; // the cell that built the face
    VOLT::vector<flat_index_t> faceOther;
    VOLT::vector<flat_index_t> faceVertexOffsets; // faceCount + 1
    VOLT::vector<flat_index_t> faceVertices; // indices of vertices, in order around the face

    flat_index_t FaceCount(void) const
    {
        return this->faceCell.size();
    }

    void Release(void)
    {
        *this = RawFaceArrays();
    }
};

//! \brief What a local builder gives the shared stage (all of it stays valid until the builder's next build)
struct RawFaces
{
    const VOLT::vector<FlatPoint> *points = nullptr; // the builder's points: the cells', then the gap, then the ghosts
    const VOLT::vector<FlatPoint> *vertices = nullptr;
    const RawFaceArrays *faces = nullptr;
    const std::vector<flat_index_t> *order = nullptr; // the cells in their build order
    flat_index_t cellCount = 0;
    // points [gapBegin, gapBegin + gapSize) must not be a kept face's other point (Delaunay's bounding points); in the output, the indices after them shift down by gapSize
    flat_index_t gapBegin = 0;
    flat_index_t gapSize = 0;
    // when true (BuildPlaneFaces), keep any face with area > 0 instead of the relative 1e-15/1e-14 area cut
    bool zeroAreaCutOnly = false;
    // optional per-raw-face flag (1 = must not be dropped by cleanup, e.g. wedge wall faces)
    const VOLT::vector<std::uint8_t> *requiredFaces = nullptr;
};

//! \brief The raw faces where a stage runs, for its loops (FinishRawFace)
struct RawFacesView
{
    const FlatPoint *points = nullptr;
    const FlatPoint *vertices = nullptr;
    const flat_index_t *faceCell = nullptr;
    const flat_index_t *faceOther = nullptr;
    const flat_index_t *faceVertexOffsets = nullptr;
    const flat_index_t *faceVertices = nullptr;
    flat_index_t gapBegin = 0;
    flat_index_t gapSize = 0;
    bool zeroAreaCutOnly = false;
};

//! \brief What failed in the shared stage, and where
struct FaceStageReport
{
    RawFaceResult result = RawFaceResult::Kept;
    flat_index_t cell = FLAT_INVALID_INDEX;
    flat_index_t other = FLAT_INVALID_INDEX;
    std::size_t droppedFaces = 0;

    bool Failed(void) const
    {
        return this->result != RawFaceResult::Kept;
    }
};

} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_RAW_FACES_HPP
