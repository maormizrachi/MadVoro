/*! \file FaceStage.hpp
  \brief The shared tessellation stage: a local builder's raw faces in, the finished cells out (cleaned faces and their
  moments, each cell's faces, the cells' volumes and centroids). Its loops are VOLT stages of "madvoro.geometry.faces"
  and "madvoro.geometry.moments". A face larger than the loops' fixed scratch is cleaned on the host, and so are the
  cell moments the static filter cannot certify (with the exact orient3d).
*/
#ifndef MADVORO_GEOMETRY_FACE_STAGE_HPP
#define MADVORO_GEOMETRY_FACE_STAGE_HPP

#include <cstdint>

#include "VOLT/Host.hpp"
#include "FlatVoronoi.hpp"
#include "RawFaces.hpp"

namespace MadVoro
{
namespace Geometry
{

//! \brief The shared stage, with its per-face arrays kept between builds
class FaceStage
{
public:
    /*! \brief The finished cells of `raw` into `out`: the kept faces in the raw order, each cell's faces in increasing
        face order, and the vertices. `looseAreaCut`: per point of the output (with no gap), whether its faces take the
        looser small-area cut */
    FaceStageReport Finish(const RawFaces &raw, const VOLT::vector<std::uint8_t> &looseAreaCut, FlatVoronoi &out);

    //! \brief Frees all internal per-face staging buffers
    void Release(void)
    {
        this->results_ = VOLT::vector<RawFaceResult>();
        this->sizes_ = VOLT::vector<flat_index_t>();
        this->cleaned_ = VOLT::vector<flat_index_t>();
        this->faceIndex_ = VOLT::vector<flat_index_t>();
        this->vertexIndex_ = VOLT::vector<flat_index_t>();
        this->areas_ = VOLT::vector<double>();
        this->cms_ = VOLT::vector<FlatPoint>();
    }

private:
    VOLT::vector<RawFaceResult> results_;
    VOLT::vector<flat_index_t> sizes_, cleaned_, faceIndex_, vertexIndex_;
    VOLT::vector<double> areas_;
    VOLT::vector<FlatPoint> cms_;
};

/*! \brief Volume and centroid of every cell of `out` (whose faces and vertices are set) into out.cellVolume and
    out.cellCM, in out.cellOrder when it lists every cell. Cells whose volumes the static filter could not certify are
    recomputed on the host with the exact orient3d. */
void ComputeCellMoments(const VOLT::vector<FlatPoint> &points, FlatVoronoi &out);

} // namespace Geometry
} // namespace MadVoro

#endif // MADVORO_GEOMETRY_FACE_STAGE_HPP
