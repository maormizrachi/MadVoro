#ifndef DELAUNAY3D_HPP
#define DELAUNAY3D_HPP 1

#include "../elementary/Tetrahedron.hpp"
#include "../elementary/PointOps.hpp"
#include <MeshDecomposer3D/hilbert/HilbertOrder3D.hpp>
#include "../utils/Predicates3D.hpp"
#include <string>
#include <vector>
#include <set>
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <algorithm>
#include <random>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include "../utils/container_utils.hpp"
#include "../exception/MadVoroException.hpp"
#include <boost/container/flat_set.hpp>

namespace MadVoro {

using namespace MadVoro::fallback;

using std::vector;

inline void ShuffleDegenerateInsertionOrder(std::vector<std::size_t>& order)
{
    std::mt19937_64 generator(0x6d6164766f726full);
    constexpr std::size_t blockSize = 1024;
    for(std::size_t begin = 0; begin < order.size(); begin += blockSize) {
        const std::size_t end = std::min(begin + blockSize, order.size());
        std::shuffle(order.begin() + begin, order.begin() + end, generator);
    }
}
using std::string;

//#define runcheks 1

namespace
{
inline bool SameDoubleBits(double const Left, double const Right)
{
    return std::memcmp(&Left, &Right, sizeof(double)) == 0;
}

template <typename PointT>
bool InsideBigTetra(PointT const& tocheck, vector<PointT> const& cor, size_t Norg)
{
    int sum = 0;
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma omp simd reduction(+:sum)
#endif 
    for(size_t i = 0; i < 4; ++i) {
        PointT normal = CrossProduct(cor[Norg + (1 + i) % 4] - cor[Norg + i], cor[Norg + (2 + i) % 4] - cor[Norg + i]);
        double s1 = ScalarProd(normal, cor[Norg + (3 + i) % 4] - cor[Norg + i]);
        double s2 = ScalarProd(normal, tocheck - cor[Norg + i]);
        sum += (s1 * s2 < 0) ? 1 : 0;
    }
    return (sum == 0);
}

template <typename PointT>

bool PlaneLineIntersection(std::array<PointT, 3> &plane, PointT const& A, PointT const& B, PointT &res)
{
    plane[1] -= plane[0];
    plane[2] -= plane[0];
    PointT N = CrossProduct(plane[1], plane[2]);
    double Nsize = ScalarProd(N, N);
    double Rmin = std::min(ScalarProd(plane[1], plane[1]), ScalarProd(plane[2], plane[2]));
    double Rmax = std::max(ScalarProd(plane[1], plane[1]), ScalarProd(plane[2], plane[2]));
    plane[1] -= plane[2];
    Rmin = std::min(Rmin, ScalarProd(plane[1], plane[1]));
    if(Nsize > (Rmin * Rmin * 1e4) || Nsize < (Rmax * Rmax * 0.01))
        return false;
    plane[1] += plane[2];
    plane[1] += plane[0];
    plane[2] += plane[0];
    PointT mu = B;
    mu -= A;
    double sp = ScalarProd(mu, N);
    if(sp * sp < ScalarProd(mu, mu) * Nsize * 1e-8)
        return false;
    double m = ScalarProd(N, plane[0] - A) / sp;
    if(m < 0 || m > 1)
        return false;
    res = A + m * mu;
    return true;
}

void GetOppositePoint(Tetrahedron const& tetra, std::size_t neighbor, size_t &res)
{
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
    for(size_t i = 0; i < 4; i++)
        if(tetra.neighbors[i] == neighbor) {
            res = i;
            return;
        }
}

void GetPointLocationInTetra(Tetrahedron const& tetra, std::size_t point, size_t &res)
{
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
    for(size_t i = 0; i < 4; i++)
        if(tetra.points[i] == point) {
            res = i;
            return;
        }
}

template <typename PointT>

std::pair<std::size_t, double> InTriangle(std::array<PointT, 3> &triangle, PointT &p)
{
    // returns the smallest area of the cross product in units of the triangle area, negative if outside
    PointT temp, d;
    triangle[1] -= triangle[0];
    triangle[2] -= triangle[0];
    CrossProduct(triangle[1], triangle[2], d);
    p -= triangle[0];
    CrossProduct(triangle[1], p, temp);
    double ad = ScalarProd(d, temp);
    p -= triangle[1];
    triangle[2] -= triangle[1];
    CrossProduct(triangle[2], p, temp);
    double bd = ScalarProd(d, temp);
    p -= triangle[2];
    triangle[2] += triangle[1];
    CrossProduct(p, triangle[2], temp);
    double cd = ScalarProd(d, temp);

    std::pair<std::size_t, double> res(0, 0);
    if(ad < 0)
        ++res.first;
    if(bd < 0)
        ++res.first;
    if(cd < 0)
        ++res.first;
    res.second = std::min(std::min(std::abs(ad), std::abs(bd)), std::abs(cd)) / (ScalarProd(d, d));
    return res;
}

bool Are44(Tetrahedron const& T0, Tetrahedron const& T1, std::size_t loc_in_0, vector<Tetrahedron> const& tetras,
    std::size_t &N3, std::size_t &N4)
{
    N3 = T0.neighbors[loc_in_0];
    size_t loc1 = 0;
    GetPointLocationInTetra(T1, T0.points[loc_in_0], loc1);
    N4 = T1.neighbors[loc1];
    for(std::size_t i = 0; i < 4; ++i)
        if(tetras[N3].neighbors[i] == N4)
            return true;
    return false;
}

}

template <typename PointT>
class Delaunay3D
{
public:
  //! \brief List of tetrahedra
  vector<Tetrahedron> tetras_;
  //! \brief List of mesh generating points
  vector<PointT> points_;
  //! \brief List of empty tetrahedra
  boost::container::flat_set<size_t> empty_tetras_;
  //! \brief Length of list of real points (the first `Norg_` points from `points_` are actually mine, the rest are ghosts)
  std::size_t Norg_; 
  //! \brief List of outside neighbours
  std::size_t outside_neighbor_;
  std::vector<std::pair<size_t, Tetrahedron>> changed_tetras_;
  std::vector<size_t> newTetras_;

  Delaunay3D();

  /*! \brief Copy constructor
    \param other Source
   */
  Delaunay3D(Delaunay3D const& other);

  /*! \brief Copy assingment
    \param other Source
    \return Reference to new object
   */
  Delaunay3D& operator=(Delaunay3D const& other);

  ~Delaunay3D();

  /*! \brief Build triangulation
    \param points Mesh generating points
    \param maxv Bounding point
    \param minv Bounding point
    \param order Sorted list of indices
   */ 
  void Build(vector<PointT> const& points, PointT const& maxv, PointT const& minv, std::vector<size_t> &order);

  /*! \brief Add new points and rebuild
    \param points New points
   */
  void BuildExtra(vector<PointT> const& points);

  /*! \brief Dump data to file
    \param filename Name of output file
   */
  void output(string const& filename) const;

  /*! \brief Validate input
    \return True if input is valid
   */
  bool CheckCorrect(void);

  //! \brief Clear data
  void Clean(void);

  //! \brief Clear data and release retained buffers
  void ReleaseMemory(void);

  // Wave 2B M3 switch (0 off, 1 fast exact path, 2 verify fast vs reference bit-for-bit).
  void SetDelaunayFastMode(int Mode)
  {
      if(Mode < 0 || Mode > 2)
          throw std::invalid_argument("MADVORO_DELAUNAY_FAST must be 0, 1 or 2");
      delaunayFastMode_ = Mode;
  }
  int GetDelaunayFastMode(void) const { return delaunayFastMode_; }

  // Wave 2B M4 circumcenter cache validity contract: invalidated on every write to tetras_[Index].
  bool IsTetraCenterValid(std::size_t Index) const
  {
      return Index < tetraCenterValid_.size() &&
             Index < tetras_.size() &&
             !tetras_[Index].isEmpty &&
             tetraCenterValid_[Index] != 0;
  }
  void MarkTetraCenterValid(std::size_t Index)
  {
      if(Index >= tetraCenterValid_.size())
          tetraCenterValid_.resize(tetras_.size(), 0);
      if(Index < tetraCenterValid_.size() && Index < tetras_.size() && !tetras_[Index].isEmpty)
          tetraCenterValid_[Index] = 1;
  }
  void InvalidateTetraCenter(std::size_t Index)
  {
      if(Index < tetraCenterValid_.size())
          tetraCenterValid_[Index] = 0;
  }
  void InvalidateAllTetraCenters(void)
  {
      std::fill(tetraCenterValid_.begin(), tetraCenterValid_.end(), static_cast<std::uint8_t>(0));
  }
private:
  struct BigTetraPlane
  {
      PointT Origin;
      PointT Normal;
      double S1 = 0.0;
  };
  void ComputeBigTetraPlanes(void);
  bool InsideBigTetraFast(PointT const& ToCheck) const;
  bool CheckInsideBigTetra(PointT const& ToCheck) const;
  double EvalOrient3d(PointT const& pa, PointT const& pb, PointT const& pc, PointT const& pd);
  double EvalInsphere(PointT const& pa, PointT const& pb, PointT const& pc, PointT const& pd, PointT const& pe);
  void InsertPoint(std::size_t index);
  std::size_t Walk(std::size_t point, std::size_t first_guess);
  std::size_t WalkFast(std::size_t point, std::size_t first_guess);
  void flip14(std::size_t point,std::size_t tetra);
  void flip23(std::size_t tetra0, std::size_t tetra1,std::size_t location0,bool flat_check);
  void flip32(std::size_t tetra0, std::size_t tetra1, std::size_t location0, std::size_t shared_loction, bool flat_check);
  void flip44(std::size_t tetra0, std::size_t tetra1, std::size_t location0, std::size_t neigh0, std::size_t neigh1);
  void FindFlip(std::size_t tetra0, std::size_t tetra1, std::size_t p, size_t p_loc, size_t other_point_loc);
  void ExactFlip(std::size_t tetra0, std::size_t tetra1, std::size_t p);
  std::size_t FindThirdNeighbor(std::size_t tetra0, std::size_t tetra1);

  std::array<PointT, 3> b3_temp_,b3_temp2_;
  std::array<PointT, 4> b4_temp_;
  std::array<PointT, 5> b5_temp_;
  //  std::array<std::size_t, 4> b4s_temp_, b4s_temp2_;
  std::array<std::size_t, 8> b8s_temp_;
  vector<std::size_t> to_check_;
  std::size_t last_checked_;
  Tetrahedron tet_temp0_, tet_temp1_, newtet_;
  std::vector<std::uint8_t> tetraCenterValid_;
  std::array<BigTetraPlane, 4> bigTetraPlanes_;
  bool bigTetraPlanesValid_ = false;
  int delaunayFastMode_ = 0;
};

template <typename PointT>
Delaunay3D<PointT>& Delaunay3D<PointT>::operator=(Delaunay3D<PointT> const& other)
{
    if(this == &other)
        return *this;
    tetras_ = other.tetras_;
    points_ = other.points_;
    empty_tetras_ = other.empty_tetras_;
    Norg_ = other.Norg_;
    outside_neighbor_ = other.outside_neighbor_;
    last_checked_ = 0;
    tetraCenterValid_ = other.tetraCenterValid_;
    bigTetraPlanes_ = other.bigTetraPlanes_;
    bigTetraPlanesValid_ = other.bigTetraPlanesValid_;
    delaunayFastMode_ = other.delaunayFastMode_;
    return *this;
}

template <typename PointT>
Delaunay3D<PointT>::Delaunay3D(Delaunay3D<PointT> const& other)
    : tetras_(other.tetras_),
      points_(other.points_),
      empty_tetras_(other.empty_tetras_),
      Norg_(other.Norg_),
      outside_neighbor_(other.outside_neighbor_),
      b3_temp_(std::array<PointT, 3>()),
      b3_temp2_(std::array<PointT, 3>()),
      b4_temp_(std::array<PointT, 4>()),
      b5_temp_(std::array<PointT, 5>()),
      /*b4s_temp_(std::array<std::size_t, 4>()),*/
      /*b4s_temp2_(std::array<std::size_t, 4>()),*/
      b8s_temp_(std::array<std::size_t, 8>()),
      to_check_(vector<std::size_t>()),
      last_checked_(0),
      tet_temp0_(Tetrahedron()),
      tet_temp1_(Tetrahedron()),
      newtet_(Tetrahedron()),
      tetraCenterValid_(other.tetraCenterValid_),
      bigTetraPlanes_(other.bigTetraPlanes_),
      bigTetraPlanesValid_(other.bigTetraPlanesValid_),
      delaunayFastMode_(other.delaunayFastMode_)
{}

template <typename PointT>
void Delaunay3D<PointT>::ComputeBigTetraPlanes(void)
{
    for(std::size_t i = 0; i < 4; ++i)
    {
        PointT const& Origin = points_[Norg_ + i];
        PointT const Normal = CrossProduct(
            points_[Norg_ + (1 + i) % 4] - Origin,
            points_[Norg_ + (2 + i) % 4] - Origin);
        double const S1 = ScalarProd(Normal, points_[Norg_ + (3 + i) % 4] - Origin);
        bigTetraPlanes_[i].Origin = Origin;
        bigTetraPlanes_[i].Normal = Normal;
        bigTetraPlanes_[i].S1 = S1;
    }
    bigTetraPlanesValid_ = true;
}

template <typename PointT>
bool Delaunay3D<PointT>::InsideBigTetraFast(PointT const& ToCheck) const
{
    if(!bigTetraPlanesValid_)
        return InsideBigTetra(ToCheck, points_, Norg_);
    int Sum = 0;
    for(std::size_t i = 0; i < 4; ++i)
    {
        double const S2 = ScalarProd(bigTetraPlanes_[i].Normal, ToCheck - bigTetraPlanes_[i].Origin);
        Sum += (bigTetraPlanes_[i].S1 * S2 < 0) ? 1 : 0;
    }
    return Sum == 0;
}

template <typename PointT>
bool Delaunay3D<PointT>::CheckInsideBigTetra(PointT const& ToCheck) const
{
    if(delaunayFastMode_ == 0)
        return InsideBigTetra(ToCheck, points_, Norg_);
    if(delaunayFastMode_ == 1)
        return InsideBigTetraFast(ToCheck);
    bool const FastRes = InsideBigTetraFast(ToCheck);
    bool const RefRes = InsideBigTetra(ToCheck, points_, Norg_);
    if(FastRes != RefRes)
    {
        std::ostringstream Msg;
        Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D InsideBigTetra fast=" << FastRes << " ref=" << RefRes;
        throw std::runtime_error(Msg.str());
    }
    return RefRes;
}

template <typename PointT>
double Delaunay3D<PointT>::EvalOrient3d(PointT const& pa, PointT const& pb, PointT const& pc, PointT const& pd)
{
    if(delaunayFastMode_ == 0)
    {
        b4_temp_[0] = pa;
        b4_temp_[1] = pb;
        b4_temp_[2] = pc;
        b4_temp_[3] = pd;
        return orient3d(b4_temp_);
    }
    if(delaunayFastMode_ == 1)
        return orient3d_direct(pa, pb, pc, pd);
    double const FastVal = orient3d_direct(pa, pb, pc, pd);
    b4_temp_[0] = pa;
    b4_temp_[1] = pb;
    b4_temp_[2] = pc;
    b4_temp_[3] = pd;
    double const RefVal = orient3d(b4_temp_);
    if(!SameDoubleBits(FastVal, RefVal))
    {
        std::ostringstream Msg;
        Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D orient3d_direct fast=" << FastVal << " ref=" << RefVal;
        throw std::runtime_error(Msg.str());
    }
    return RefVal;
}

template <typename PointT>
double Delaunay3D<PointT>::EvalInsphere(PointT const& pa, PointT const& pb, PointT const& pc,
                                        PointT const& pd, PointT const& pe)
{
    if(delaunayFastMode_ == 0)
    {
        b5_temp_[0] = pa;
        b5_temp_[1] = pb;
        b5_temp_[2] = pc;
        b5_temp_[3] = pd;
        b5_temp_[4] = pe;
        return insphere(b5_temp_);
    }
    if(delaunayFastMode_ == 1)
        return insphere_direct(pa, pb, pc, pd, pe);
    double const FastVal = insphere_direct(pa, pb, pc, pd, pe);
    b5_temp_[0] = pa;
    b5_temp_[1] = pb;
    b5_temp_[2] = pc;
    b5_temp_[3] = pd;
    b5_temp_[4] = pe;
    double const RefVal = insphere(b5_temp_);
    if(!SameDoubleBits(FastVal, RefVal))
    {
        std::ostringstream Msg;
        Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D insphere_direct fast=" << FastVal << " ref=" << RefVal;
        throw std::runtime_error(Msg.str());
    }
    return RefVal;
}

template <typename PointT>
void Delaunay3D<PointT>::flip23(std::size_t tetra0, std::size_t tetra1, std::size_t location0, bool flat_check)
{
    bool used_empty = false;
    std::size_t Nloc = tetras_.size();
    if(!empty_tetras_.empty()) {
        used_empty = true;
        Nloc = *empty_tetras_.begin();
        empty_tetras_.erase(empty_tetras_.begin());
    }

    // location is the location of the point in tetra that is not in the joint triangle
    tet_temp0_ = tetras_[tetra0];
    tet_temp1_ = tetras_[tetra1];

    if(!tetras_[tetra0].newTetra) {
        changed_tetras_.push_back({tetra0, tetras_[tetra0]});
    }
    if(!tetras_[tetra1].newTetra) {
        changed_tetras_.push_back({tetra1, tetras_[tetra1]});
    }

    size_t location1 = 0;
    GetOppositePoint(tet_temp1_, tetra0, location1);

    newtet_.points[1] = tet_temp0_.points[(location0 + 1) % 4];
    newtet_.points[2] = tet_temp0_.points[(location0 + 2) % 4];

    if(location0 % 2 == 1) {
        newtet_.points[0] = tet_temp1_.points[location1];
        newtet_.points[3] = tet_temp0_.points[location0];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 3) % 4], loctemp);
        newtet_.neighbors[3] = tet_temp1_.neighbors[loctemp];
        newtet_.neighbors[0] = tet_temp0_.neighbors[(location0 + 3) % 4];
        if(newtet_.neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[0]], tetra0, loctemp);
            tetras_[newtet_.neighbors[0]].neighbors[loctemp] = Nloc;
        }
        if(newtet_.neighbors[3] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[3]], tetra1, loctemp);
            tetras_[newtet_.neighbors[3]].neighbors[loctemp] = Nloc;
        }
    }
    else {
        newtet_.points[3] = tet_temp1_.points[location1];
        newtet_.points[0] = tet_temp0_.points[location0];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 3) % 4], loctemp);
        newtet_.neighbors[0] = tet_temp1_.neighbors[loctemp];
        newtet_.neighbors[3] = tet_temp0_.neighbors[(location0 + 3) % 4];
        if(newtet_.neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[0]], tetra1, loctemp);
            tetras_[newtet_.neighbors[0]].neighbors[loctemp] = Nloc;
        }
        if(newtet_.neighbors[3] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[3]], tetra0, loctemp);
            tetras_[newtet_.neighbors[3]].neighbors[loctemp] = Nloc;
        }
    }
    newtet_.neighbors[1] = tetra0;
    newtet_.neighbors[2] = tetra1;

    // mark tetras as new (need to be checked)
    tetras_[tetra0].checkBig = true;
    tetras_[tetra1].checkBig = true;
    newtet_.checkBig = true;

    tetras_[tetra0].newTetra = true;
    tetras_[tetra1].newTetra = true;
    tetras_[tetra0].isEmpty = false;
    tetras_[tetra1].isEmpty = false;
    newtet_.newTetra = true;
    newtet_.isEmpty = false;
    newTetras_.push_back(tetra0);
    newTetras_.push_back(tetra1);

    if(used_empty) {
        tetras_[Nloc] = std::move(newtet_);
        InvalidateTetraCenter(Nloc);
        newTetras_.push_back(Nloc);
    }
    else {
        newTetras_.push_back(tetras_.size());
        tetras_.emplace_back(newtet_);
        tetraCenterValid_.push_back(0);
    }
    InvalidateTetraCenter(tetra0);
    InvalidateTetraCenter(tetra1);

    if(location0 % 2 == 0) {
        tetras_[tetra0].points[0] = tet_temp0_.points[location0];
        tetras_[tetra0].points[3] = tet_temp1_.points[location1];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 1) % 4], loctemp);
        tetras_[tetra0].neighbors[0] = tet_temp1_.neighbors[loctemp];
        tetras_[tetra0].neighbors[3] = tet_temp0_.neighbors[(location0 + 1) % 4];
        if(tetras_[tetra0].neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[tetras_[tetra0].neighbors[0]], tetra1, loctemp);
            tetras_[tetras_[tetra0].neighbors[0]].neighbors[loctemp] = tetra0;
        }
    }
    else {
        tetras_[tetra0].points[3] = tet_temp0_.points[location0];
        tetras_[tetra0].points[0] = tet_temp1_.points[location1];
        tetras_[tetra0].neighbors[0] = tet_temp0_.neighbors[(location0 + 1) % 4];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 1) % 4], loctemp);
        tetras_[tetra0].neighbors[3] = tet_temp1_.neighbors[loctemp];
        if(tetras_[tetra0].neighbors[3] != outside_neighbor_) {
            GetOppositePoint(tetras_[tetras_[tetra0].neighbors[3]], tetra1, loctemp);
            tetras_[tetras_[tetra0].neighbors[3]].neighbors[loctemp] = tetra0;
        }
    }
    tetras_[tetra0].points[1] = tet_temp0_.points[(location0 + 2) % 4];
    tetras_[tetra0].points[2] = tet_temp0_.points[(location0 + 3) % 4];
    tetras_[tetra0].neighbors[1] = tetra1;
    tetras_[tetra0].neighbors[2] = Nloc;

    if(location0 % 2 == 0) {
        tetras_[tetra1].points[0] = tet_temp0_.points[location0];
        tetras_[tetra1].points[3] = tet_temp1_.points[location1];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 2) % 4], loctemp);
        tetras_[tetra1].neighbors[0] = tet_temp1_.neighbors[loctemp];
        tetras_[tetra1].neighbors[3] = tet_temp0_.neighbors[(location0 + 2) % 4];
        if(tetras_[tetra1].neighbors[3] != outside_neighbor_) {
            GetOppositePoint(tetras_[tetras_[tetra1].neighbors[3]], tetra0, loctemp);
            tetras_[tetras_[tetra1].neighbors[3]].neighbors[loctemp] = tetra1;
        }
    }
    else {
        tetras_[tetra1].points[0] = tet_temp1_.points[location1];
        tetras_[tetra1].points[3] = tet_temp0_.points[location0];
        size_t loctemp = 0;
        GetPointLocationInTetra(tet_temp1_, tet_temp0_.points[(location0 + 2) % 4], loctemp);
        tetras_[tetra1].neighbors[0] = tet_temp0_.neighbors[(location0 + 2) % 4];
        tetras_[tetra1].neighbors[3] = tet_temp1_.neighbors[loctemp];
        if(tetras_[tetra1].neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[tetras_[tetra1].neighbors[0]], tetra0, loctemp);
            tetras_[tetras_[tetra1].neighbors[0]].neighbors[loctemp] = tetra1;
        }
    }
    tetras_[tetra1].points[1] = tet_temp0_.points[(location0 + 3) % 4];
    tetras_[tetra1].points[2] = tet_temp0_.points[(location0 + 1) % 4];
    tetras_[tetra1].neighbors[1] = Nloc;
    tetras_[tetra1].neighbors[2] = tetra0;

    if(flat_check) {
        double orient = EvalOrient3d(
            points_[tetras_[Nloc].points[0]], points_[tetras_[Nloc].points[1]],
            points_[tetras_[Nloc].points[2]], points_[tetras_[Nloc].points[3]]);
        if(MadVoro::ContainerOps::close2zero(orient)) {
            std::size_t my_loc = 0;
            GetPointLocationInTetra(tetras_[Nloc], tet_temp0_.points[location0], my_loc);
            std::size_t neigh = tetras_[Nloc].neighbors[my_loc];
            std::size_t opp = 0;
            GetOppositePoint(tetras_[neigh], Nloc, opp);
            double o = EvalOrient3d(
                points_[tetras_[Nloc].points[(my_loc + 1) % 4]],
                points_[tetras_[Nloc].points[(my_loc + 2) % 4]],
                points_[tetras_[Nloc].points[(my_loc + 3) % 4]],
                points_[tetras_[neigh].points[opp]]);
            o *= 1.0 - static_cast<double>(2 * (location0 % 2));
            if(o > 0) {
                std::size_t temp = tetras_[Nloc].points[0];
                tetras_[Nloc].points[0] = tetras_[Nloc].points[1];
                tetras_[Nloc].points[1] = temp;
                temp = tetras_[Nloc].neighbors[0];
                tetras_[Nloc].neighbors[0] = tetras_[Nloc].neighbors[1];
                tetras_[Nloc].neighbors[1] = temp;
            }
        }

        orient = EvalOrient3d(
            points_[tetras_[tetra0].points[0]], points_[tetras_[tetra0].points[1]],
            points_[tetras_[tetra0].points[2]], points_[tetras_[tetra0].points[3]]);
        if(MadVoro::ContainerOps::close2zero(orient)) {
            std::size_t my_loc = 0;
            GetPointLocationInTetra(tetras_[tetra0], tet_temp0_.points[location0], my_loc);
            std::size_t neigh = tetras_[tetra0].neighbors[my_loc];
            std::size_t opp = 0;
            GetOppositePoint(tetras_[neigh], tetra0, opp);
            double o = EvalOrient3d(
                points_[tetras_[tetra0].points[(my_loc + 1) % 4]],
                points_[tetras_[tetra0].points[(my_loc + 2) % 4]],
                points_[tetras_[tetra0].points[(my_loc + 3) % 4]],
                points_[tetras_[neigh].points[opp]]);
            o *= 1.0 - static_cast<double>(2 * (location0 % 2));
            if(o > 0) {
                std::size_t temp = tetras_[tetra0].points[0];
                tetras_[tetra0].points[0] = tetras_[tetra0].points[1];
                tetras_[tetra0].points[1] = temp;
                temp = tetras_[tetra0].neighbors[0];
                tetras_[tetra0].neighbors[0] = tetras_[tetra0].neighbors[1];
                tetras_[tetra0].neighbors[1] = temp;
            }
        }
        orient = EvalOrient3d(
            points_[tetras_[tetra1].points[0]], points_[tetras_[tetra1].points[1]],
            points_[tetras_[tetra1].points[2]], points_[tetras_[tetra1].points[3]]);
        if(MadVoro::ContainerOps::close2zero(orient)) {
            std::size_t my_loc = 0;
            GetPointLocationInTetra(tetras_[tetra1], tet_temp0_.points[location0], my_loc);
            std::size_t neigh = tetras_[tetra1].neighbors[my_loc];
            std::size_t opp = 0;
            GetOppositePoint(tetras_[neigh], tetra1, opp);
            double o = EvalOrient3d(
                points_[tetras_[tetra1].points[(my_loc + 1) % 4]],
                points_[tetras_[tetra1].points[(my_loc + 2) % 4]],
                points_[tetras_[tetra1].points[(my_loc + 3) % 4]],
                points_[tetras_[neigh].points[opp]]);
            o *= 1.0 - static_cast<double>(2 * (location0 % 2));
            if(o > 0) {
                std::size_t temp = tetras_[tetra1].points[0];
                tetras_[tetra1].points[0] = tetras_[tetra1].points[1];
                tetras_[tetra1].points[1] = temp;
                temp = tetras_[tetra1].neighbors[0];
                tetras_[tetra1].neighbors[0] = tetras_[tetra1].neighbors[1];
                tetras_[tetra1].neighbors[1] = temp;
            }
        }
    }

    to_check_.push_back(tetra0);
    to_check_.push_back(tetra1);
    to_check_.push_back(Nloc);
}

template <typename PointT>
void Delaunay3D<PointT>::flip32(std::size_t tetra0, std::size_t tetra1, std::size_t location0, std::size_t shared_loction, bool flat_check)
{
    // shared_loction is the point that is to be shared in the 2 new tetras. It is the point opposite to the shared edge by the three tetras in the triangle joint with the two tetras to check
    std::size_t other_point = 20, other_point2 = 20;
    for(std::size_t i = 0; i < 4; ++i) {
        if(i == location0 || i == shared_loction)
            continue;
        if(other_point == 20)
            other_point = i;
        else
            other_point2 = i;
    }

    std::size_t location1 = 0;
    GetOppositePoint(tetras_[tetra1], tetra0, location1);
    std::size_t third_tetra = tetras_[tetra0].neighbors[shared_loction];
    tet_temp0_ = tetras_[tetra0];

    if(!tetras_[tetra0].newTetra) {
        changed_tetras_.push_back({tetra0, tetras_[tetra0]});
    }
    if(!tetras_[tetra1].newTetra) {
        changed_tetras_.push_back({tetra1, tetras_[tetra1]});
    }

    if(location0 % 2 == 0) {
        newtet_.points[0] = tetras_[tetra0].points[location0];
        newtet_.points[1] = tetras_[tetra0].points[shared_loction];
        size_t loctemp = 0;
        GetPointLocationInTetra(tetras_[tetra1], tetras_[tetra0].points[other_point2], loctemp);
        newtet_.neighbors[0] = tetras_[tetra1].neighbors[loctemp];
        GetPointLocationInTetra(tetras_[third_tetra], tetras_[tetra0].points[other_point2], loctemp);
        newtet_.neighbors[1] = tetras_[third_tetra].neighbors[loctemp];
        if(newtet_.neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[0]], tetra1, loctemp);
            tetras_[newtet_.neighbors[0]].neighbors[loctemp] = tetra0;
        }
        if(newtet_.neighbors[1] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[1]], third_tetra, loctemp);
            tetras_[newtet_.neighbors[1]].neighbors[loctemp] = tetra0;
        }
    }
    else {
        newtet_.points[0] = tetras_[tetra0].points[shared_loction];
        newtet_.points[1] = tetras_[tetra0].points[location0];
        size_t loctemp = 0;
        GetPointLocationInTetra(tetras_[tetra1], tetras_[tetra0].points[other_point2], loctemp);
        newtet_.neighbors[1] = tetras_[tetra1].neighbors[loctemp];
        GetPointLocationInTetra(tetras_[third_tetra], tetras_[tetra0].points[other_point2], loctemp);
        newtet_.neighbors[0] = tetras_[third_tetra].neighbors[loctemp];
        if(newtet_.neighbors[1] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[1]], tetra1, loctemp);
            tetras_[newtet_.neighbors[1]].neighbors[loctemp] = tetra0;
        }
        if(newtet_.neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[0]], third_tetra, loctemp);
            tetras_[newtet_.neighbors[0]].neighbors[loctemp] = tetra0;
        }
    }
    newtet_.points[2] = tetras_[tetra0].points[other_point];
    newtet_.points[3] = tetras_[tetra1].points[location1];

    newtet_.neighbors[2] = tetra1;
    newtet_.neighbors[3] = tetras_[tetra0].neighbors[other_point2];
    newtet_.isEmpty = false;
    if(flat_check) {
        if(EvalOrient3d(points_[newtet_.points[0]], points_[newtet_.points[1]],
                        points_[newtet_.points[2]], points_[newtet_.points[3]]) > 0) {
            std::size_t temp = newtet_.points[0];
            newtet_.points[0] = newtet_.points[1];
            newtet_.points[1] = temp;
            temp = newtet_.neighbors[0];
            newtet_.neighbors[0] = newtet_.neighbors[1];
            newtet_.neighbors[1] = temp;
        }
    }
    tetras_[tetra0] = std::move(newtet_);
    InvalidateTetraCenter(tetra0);

    if(location0 % 2 == 1) {
        newtet_.points[0] = tet_temp0_.points[location0];
        newtet_.points[1] = tet_temp0_.points[shared_loction];
        size_t loctemp = 0;
        GetPointLocationInTetra(tetras_[tetra1], tet_temp0_.points[other_point], loctemp);
        newtet_.neighbors[0] = tetras_[tetra1].neighbors[loctemp];
        GetPointLocationInTetra(tetras_[third_tetra], tet_temp0_.points[other_point], loctemp);
        newtet_.neighbors[1] = tetras_[third_tetra].neighbors[loctemp];
        if(newtet_.neighbors[1] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[1]], third_tetra, loctemp);
            tetras_[newtet_.neighbors[1]].neighbors[loctemp] = tetra1;
        }
    }
    else {
        newtet_.points[0] = tet_temp0_.points[shared_loction];
        newtet_.points[1] = tet_temp0_.points[location0];
        size_t loctemp = 0;
        GetPointLocationInTetra(tetras_[tetra1], tet_temp0_.points[other_point], loctemp);
        newtet_.neighbors[1] = tetras_[tetra1].neighbors[loctemp];
        GetPointLocationInTetra(tetras_[third_tetra], tet_temp0_.points[other_point], loctemp);
        newtet_.neighbors[0] = tetras_[third_tetra].neighbors[loctemp];
        if(newtet_.neighbors[0] != outside_neighbor_) {
            GetOppositePoint(tetras_[newtet_.neighbors[0]], third_tetra, loctemp);
            tetras_[newtet_.neighbors[0]].neighbors[loctemp] = tetra1;
        }
    }
    newtet_.points[2] = tet_temp0_.points[other_point2];
    newtet_.points[3] = tetras_[tetra1].points[location1];

    newtet_.neighbors[2] = tetra0;
    newtet_.neighbors[3] = tet_temp0_.neighbors[other_point];
    if(newtet_.neighbors[3] != outside_neighbor_) {
        size_t loctemp = 0;
        GetOppositePoint(tetras_[newtet_.neighbors[3]], tetra0, loctemp);
        tetras_[newtet_.neighbors[3]].neighbors[loctemp] = tetra1;
    }
    newtet_.isEmpty = false;
    if(flat_check) {
        if(EvalOrient3d(points_[newtet_.points[0]], points_[newtet_.points[1]],
                        points_[newtet_.points[2]], points_[newtet_.points[3]]) > 0) {
            std::size_t temp = newtet_.points[0];
            newtet_.points[0] = newtet_.points[1];
            newtet_.points[1] = temp;
            temp = newtet_.neighbors[0];
            newtet_.neighbors[0] = newtet_.neighbors[1];
            newtet_.neighbors[1] = temp;
        }
    }
    tetras_[tetra1] = newtet_;
    InvalidateTetraCenter(tetra1);

    // mark tetras as new (need to be checked)
    tetras_[tetra0].checkBig = true;
    tetras_[tetra1].checkBig = true;
    tetras_[tetra0].newTetra = true;
    tetras_[tetra1].newTetra = true;
    tetras_[tetra0].isEmpty = false;
    tetras_[tetra1].isEmpty = false;
    newTetras_.push_back(tetra0);
    newTetras_.push_back(tetra1);

    to_check_.push_back(tetra0);
    to_check_.push_back(tetra1);

    empty_tetras_.insert(third_tetra);
    tetras_[third_tetra].isEmpty = true;
    InvalidateTetraCenter(third_tetra);
    if(third_tetra == last_checked_)
        last_checked_ = tetra0;
}

template <typename PointT>
void Delaunay3D<PointT>::flip44(std::size_t tetra0, std::size_t tetra1, std::size_t location0, std::size_t neigh0, std::size_t neigh1)
{
    std::size_t shared_location = 20;
    for(std::size_t i = 0; i < 4; ++i) {
        if(tetras_[neigh0].neighbors[i] == tetra0) {
            shared_location = i;
            break;
        }
    }
    assert(shared_location != 20);

    flip23(tetra0, tetra1, location0, true);
    location0 = 20;
    for(std::size_t i = 0; i < 4; ++i) {
        if(tetras_[neigh0].neighbors[i] == neigh1) {
            location0 = i;
            break;
        }
    }
    assert(location0 != 20);

    flip32(neigh0, neigh1, location0, shared_location, true);
}

template <typename PointT>
Delaunay3D<PointT>::Delaunay3D()
    : tetras_(vector<Tetrahedron>()),
      points_(vector<PointT>()),
      empty_tetras_(boost::container::flat_set<size_t>()),
      Norg_(0),
      outside_neighbor_(0),
      b3_temp_(std::array<PointT, 3>()),
      b3_temp2_(std::array<PointT, 3>()),
      b4_temp_(std::array<PointT, 4>()),
      b5_temp_(std::array<PointT, 5>()),
      /*b4s_temp_(std::array<std::size_t, 4>()),*/
      /*b4s_temp2_(std::array<std::size_t, 4>()), */
      b8s_temp_(std::array<std::size_t, 8>()),
      to_check_(vector<std::size_t>()),
      last_checked_(0),
      tet_temp0_(Tetrahedron()),
      tet_temp1_(Tetrahedron()),
      newtet_(Tetrahedron())
{
    empty_tetras_.reserve(15);
    to_check_.reserve(100);
}

template <typename PointT>
Delaunay3D<PointT>::~Delaunay3D()
{}

template <typename PointT>
void Delaunay3D<PointT>::BuildExtra(vector<PointT> const& points)
{
    if(points_.size() < 4 || Norg_ > points_.size() - 4)
    {
        MadVoro::Exception::MadVoroException eo(
            "Delaunay3D::BuildExtra requires an initialized bounding tetrahedron");
        eo.addEntry("point count", points_.size());
        eo.addEntry("original point count", Norg_);
        throw eo;
    }
    if(points.empty())
        return;

    std::vector<PointT> predicatePoints;
    bool AllLatticeIntegers = true;
    if(delaunayFastMode_ != 0)
    {
        std::size_t const TotalCount = (points_.size() - 4) + points.size();
        AllLatticeIntegers = TotalCount >= 8;
        auto const CheckLatticeRange = [&](PointT const* Data, std::size_t Count)
        {
            std::int64_t Dummy = 0;
            for(std::size_t k = 0; AllLatticeIntegers && k < Count; ++k)
                if(!lattice_integer(Data[k].x, Dummy) ||
                   !lattice_integer(Data[k].y, Dummy) ||
                   !lattice_integer(Data[k].z, Dummy))
                    AllLatticeIntegers = false;
        };
        if(AllLatticeIntegers)
            CheckLatticeRange(points_.data(), Norg_);
        if(AllLatticeIntegers && points_.size() > Norg_ + 4)
            CheckLatticeRange(points_.data() + Norg_ + 4, points_.size() - (Norg_ + 4));
        if(AllLatticeIntegers)
            CheckLatticeRange(points.data(), points.size());
    }
    if(delaunayFastMode_ != 1 || AllLatticeIntegers)
    {
        predicatePoints.reserve((points_.size() - 4) + points.size());
        predicatePoints.insert(predicatePoints.end(), points_.begin(),
            points_.begin() + Norg_);
        predicatePoints.insert(predicatePoints.end(), points_.begin() + Norg_ + 4,
            points_.end());
        predicatePoints.insert(predicatePoints.end(), points.begin(), points.end());
    }
    LatticePredicateScope predicateScope(predicatePoints);
    if(delaunayFastMode_ == 2 && !AllLatticeIntegers && predicateScope.active())
        throw std::runtime_error(
            "MADVORO_VERIFY_MISMATCH: Delaunay3D LatticePredicateScope short-circuit disagreed with reference");
    size_t Nstart = points_.size();
    points_.insert(points_.end(), points.begin(), points.end());
    size_t N = points.size();
    std::vector<size_t> order = HilbertOrder3D(points);
    if(predicateScope.active())
        ShuffleDegenerateInsertionOrder(order);
    assert(to_check_.empty());
    for(std::size_t i = 0; i < N; ++i) {
        if(CheckInsideBigTetra(points_[order[i] + Nstart])) {
            InsertPoint(order[i] + Nstart);
        }
    }
}

template <typename PointT>
void Delaunay3D<PointT>::Build(vector<PointT> const& points, PointT const& maxv, PointT const& minv,
    std::vector<size_t>& order)
{
    LatticePredicateScope predicateScope(points);
    empty_tetras_.clear();
    std::size_t Norg = points.size();
    Norg_ = Norg;
    points_.clear();
    points_.reserve(Norg + static_cast<std::size_t>(std::pow(Norg, 0.6666) * 14));
    points_.assign(points.begin(), points.end());
    // Create bounding tetrahedron: equilateral-triangle base at z_base, apex above
    double const cx = 0.5 * (minv.x + maxv.x);
    double const cy = 0.5 * (minv.y + maxv.y);
    double hx = 0.5 * (maxv.x - minv.x);
    double hy = 0.5 * (maxv.y - minv.y);
    double hz = 0.5 * (maxv.z - minv.z);
    double const scale = std::max({hx, hy, hz, 1e-14});
    hx = std::max(hx, 1e-2 * scale);
    hy = std::max(hy, 1e-2 * scale);
    hz = std::max(hz, 1e-2 * scale);
    double const m = 2000.0;
    double const padding = 600.0;
    double const R_min = std::max(2.0 * hy, std::sqrt(3.0) * hx + hy);
    double const R_base = padding * R_min * 2.0 * (1.0 + m) / m;
    double const z_base = minv.z - m * hz;
    double const z_top  = maxv.z + m * hz;
    double const sqrt3_half = std::sqrt(3.0) / 2.0;
    points_.push_back(PointT(cx,                        cy + R_base,       z_base));
    points_.push_back(PointT(cx + R_base * sqrt3_half,  cy - R_base / 2.0, z_base));
    points_.push_back(PointT(cx - R_base * sqrt3_half,  cy - R_base / 2.0, z_base));
    points_.push_back(PointT(cx, cy, z_top));
    ComputeBigTetraPlanes();
    // Create large tetra
    outside_neighbor_ = std::numeric_limits<std::size_t>::max();
    Tetrahedron tetra;
    tetra.points[0] = Norg;
    tetra.points[1] = Norg + 2;
    tetra.points[2] = Norg + 1;
    tetra.points[3] = Norg + 3;
    tetra.neighbors[0] = outside_neighbor_;
    tetra.neighbors[1] = outside_neighbor_;
    tetra.neighbors[2] = outside_neighbor_;
    tetra.neighbors[3] = outside_neighbor_;
    tetras_.reserve(points_.capacity() * 7);
    tetraCenterValid_.reserve(points_.capacity() * 7);
    tetras_.push_back(tetra);
    tetraCenterValid_.assign(tetras_.size(), 0);
    last_checked_ = 0;

    assert(to_check_.empty());
    if(order.empty()) {
        order = HilbertOrder3D(points);
    }
    if(predicateScope.active())
        ShuffleDegenerateInsertionOrder(order);
    for(std::size_t i = 0; i < Norg; ++i) {
        InsertPoint(order[i]);
    }
}

template <typename PointT>
void Delaunay3D<PointT>::output(string const& filename) const
{
    std::ofstream fh(filename.c_str(), std::ios::out | std::ostream::binary);

    std::size_t temp = tetras_.size() - empty_tetras_.size();
    fh.write(reinterpret_cast<const char*>(&temp), sizeof(std::size_t));
    temp = points_.size();
    fh.write(reinterpret_cast<const char*>(&Norg_), sizeof(std::size_t));
    fh.write(reinterpret_cast<const char*>(&temp), sizeof(std::size_t));

    for(std::size_t i = 0; i < points_.size(); ++i) {
        fh.write(reinterpret_cast<const char*>(&points_[i].x), sizeof(double));
        fh.write(reinterpret_cast<const char*>(&points_[i].y), sizeof(double));
        fh.write(reinterpret_cast<const char*>(&points_[i].z), sizeof(double));
    }

    for(std::size_t i = 0; i < tetras_.size(); ++i) {
        if(empty_tetras_.find(i) == empty_tetras_.end()) {
            for(std::size_t j = 0; j < 4; ++j) {
                fh.write(reinterpret_cast<const char*>(&tetras_[i].points[j]), sizeof(std::size_t));
            }
        }
    }

    fh.close();
}

template <typename PointT>
std::size_t Delaunay3D<PointT>::FindThirdNeighbor(std::size_t tetra0, std::size_t tetra1)
{
    for(size_t i = 0; i < 4; ++i) {
        for(size_t j = 0; j < 4; ++j) {
            if(tetras_[tetra0].neighbors[i] == tetras_[tetra1].neighbors[j]) {
                b8s_temp_[0] = tetras_[tetra1].neighbors[j];
                return 1;
            }
        }
    }
    return 0;
}

template <typename PointT>
void Delaunay3D<PointT>::ExactFlip(std::size_t tetra0, std::size_t tetra1, std::size_t p)
{
    std::size_t out_counter = 0;
    std::size_t other_point = 0;
    std::size_t in_counter = 0;
    std::size_t flat_counter = 0;
    std::array<std::size_t, 3> out_check;
    Tetrahedron const& T0 = tetras_[tetra0];
    Tetrahedron const& T1 = tetras_[tetra1];
    std::size_t p_loc = 0;
    GetPointLocationInTetra(T0, p, p_loc);
    for(size_t i = 0; i < 3; ++i)
        b3_temp_[i] = points_[T0.points[(p_loc + 1 + static_cast<size_t>(i)) % 4]];

    for(size_t i = 0; i < 4; i++) {
        if(T1.neighbors[i] == tetra0) {
            other_point = T1.points[i];
            break;
        }
    }

    double test0 = EvalOrient3d(b3_temp_[1], b3_temp_[2], points_[p], b3_temp_[0]);
    if(MadVoro::ContainerOps::close2zero(test0))
        in_counter++;
    double test1 = EvalOrient3d(b3_temp_[1], b3_temp_[2], points_[p], points_[other_point]);
    if(MadVoro::ContainerOps::close2zero(test1))
        flat_counter++;
    if(test0 * test1 > 0)
        out_check[0] = 0;
    else {
        out_check[0] = 1;
        ++out_counter;
    }

    test0 = EvalOrient3d(b3_temp_[2], b3_temp_[0], points_[p], b3_temp_[1]);
    if(MadVoro::ContainerOps::close2zero(test0))
        in_counter++;
    test1 = EvalOrient3d(b3_temp_[2], b3_temp_[0], points_[p], points_[other_point]);
    if(MadVoro::ContainerOps::close2zero(test1))
        flat_counter++;
    if(test0 * test1 > 0)
        out_check[1] = 0;
    else {
        out_check[1] = 1;
        ++out_counter;
    }

    test0 = EvalOrient3d(b3_temp_[0], b3_temp_[1], points_[p], b3_temp_[2]);
    // if(std::abs(test0) < 1e-12)
    if(MadVoro::ContainerOps::close2zero(std::abs(test0)))
        in_counter++;
    test1 = EvalOrient3d(b3_temp_[0], b3_temp_[1], points_[p], points_[other_point]);
    if(MadVoro::ContainerOps::close2zero(test1))
        flat_counter++;
    if(test0 * test1 > 0)
        out_check[2] = 0;
    else {
        out_check[2] = 1;
        ++out_counter;
    }

    if(out_counter == 0)
        flip23(tetra0, tetra1, p_loc, true);
    else {
        if(out_counter == 1) {
            std::size_t N_shared = FindThirdNeighbor(tetra0, tetra1);
            if(N_shared == 1) {
                std::size_t shared_loc = 0;
                GetOppositePoint(tetras_[tetra0], b8s_temp_[0], shared_loc);
                flip32(tetra0, tetra1, p_loc, shared_loc, true);
                return;
            }
            else {
                if(flat_counter > 0) {
                    for(std::size_t i = 0; i < 3; ++i) {
                        std::size_t N3 = 0, N4 = 0;
                        if(out_check[i] == 1 && Are44(T0, T1, (p_loc + i + 1) % 4, tetras_, N3, N4)) {
                            flip44(tetra0, tetra1, p_loc, N3, N4);
                            return;
                        }
                    }
                }
            }
        }
        else {
            if(in_counter == 3) { // tetra0 is flat
                //is a 32 flip possible?
                std::size_t N_shared = FindThirdNeighbor(tetra0, tetra1);
                if(N_shared == 1) {
                    std::size_t shared_loc = 0;
                    GetOppositePoint(tetras_[tetra0], b8s_temp_[0], shared_loc);
                    flip32(tetra0, tetra1, p_loc, shared_loc, true);
                    return;
                }
                else
                    flip23(tetra0, tetra1, p_loc, true);
            }
        }
    }
}

template <typename PointT>
void Delaunay3D<PointT>::FindFlip(std::size_t tetra0, std::size_t tetra1, std::size_t p, size_t p_loc, size_t other_point_loc)
{
    size_t* tetcheck = tetras_[tetra0].points;
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
#pragma ivdep
#endif
    for(std::size_t i = 0; i < 3; ++i) {
        //b3_temp_[i] = points_[tetras_[tetra0].points[(p_loc + i + 1) % 4]];
        b3_temp_[i] = points_[tetcheck[(p_loc + i + 1) % 4]];
    }
    PointT intersection;
    bool good_intersection = PlaneLineIntersection(b3_temp_, points_[p],
        points_[tetras_[tetra1].points[other_point_loc]], intersection);
    std::pair<std::size_t, double> outside_intersection;
    if(!good_intersection)
        outside_intersection.second = 0;
    else
        outside_intersection = InTriangle(b3_temp_, intersection);
    if(outside_intersection.second < 1e-6) {
        ExactFlip(tetra0, tetra1, p);
        return;
    }
    if(outside_intersection.first == 0) {
        flip23(tetra0, tetra1, p_loc, false);
        return;
    }
    if(outside_intersection.first == 1) {
        // Do we have a shared neighbor?
        std::size_t Nshared = FindThirdNeighbor(tetra0, tetra1);
        if(Nshared == 1) {
            std::size_t shared_loc = 0;
            GetOppositePoint(tetras_[tetra0], b8s_temp_[0], shared_loc);
            flip32(tetra0, tetra1, p_loc, shared_loc, false);
        }
    }
}

template <typename PointT>
void Delaunay3D<PointT>::InsertPoint(std::size_t index)
{
    if (!CheckInsideBigTetra(points_[index])) {
        MadVoro::Exception::MadVoroException eo("Point is outside the bounding tetrahedron");
        eo.addEntry("point index", index);
        eo.addEntry("x", points_[index].x);
        eo.addEntry("y", points_[index].y);
        eo.addEntry("z", points_[index].z);
        eo.addEntry("big tetra v0 x", points_[Norg_].x);
        eo.addEntry("big tetra v0 y", points_[Norg_].y);
        eo.addEntry("big tetra v0 z", points_[Norg_].z);
        eo.addEntry("big tetra v1 x", points_[Norg_ + 1].x);
        eo.addEntry("big tetra v1 y", points_[Norg_ + 1].y);
        eo.addEntry("big tetra v1 z", points_[Norg_ + 1].z);
        eo.addEntry("big tetra v2 x", points_[Norg_ + 2].x);
        eo.addEntry("big tetra v2 y", points_[Norg_ + 2].y);
        eo.addEntry("big tetra v2 z", points_[Norg_ + 2].z);
        eo.addEntry("big tetra v3 x", points_[Norg_ + 3].x);
        eo.addEntry("big tetra v3 y", points_[Norg_ + 3].y);
        eo.addEntry("big tetra v3 z", points_[Norg_ + 3].z);
        throw eo;
    }
    std::size_t to_split = 0;
    if(delaunayFastMode_ == 0)
        to_split = Walk(index, last_checked_);
    else if(delaunayFastMode_ == 1)
        to_split = WalkFast(index, last_checked_);
    else
    {
        std::size_t const FastSplit = WalkFast(index, last_checked_);
        std::size_t const RefSplit = Walk(index, last_checked_);
        if(FastSplit != RefSplit)
        {
            std::ostringstream Msg;
            Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D Walk mismatch for point " << index
                << " fast=" << FastSplit << " ref=" << RefSplit;
            throw std::runtime_error(Msg.str());
        }
        to_split = RefSplit;
    }
    last_checked_ = to_split;
    flip14(index, to_split);
    while(!to_check_.empty()) {
        std::size_t cur_check = to_check_.back();
        to_check_.pop_back();
        if(delaunayFastMode_ == 0) {
            size_t p_loc = 0;
            GetPointLocationInTetra(tetras_[cur_check], index, p_loc);
            std::size_t to_flip = tetras_[cur_check].neighbors[p_loc];
            if(to_flip == outside_neighbor_ || (empty_tetras_.find(cur_check) != empty_tetras_.end()))
                continue;
            size_t other_point_loc = 0;
            GetOppositePoint(tetras_[to_flip], cur_check, other_point_loc);
            b5_temp_[4] = points_[tetras_[to_flip].points[other_point_loc]];
            b5_temp_[0] = points_[tetras_[cur_check].points[0]];
            b5_temp_[1] = points_[tetras_[cur_check].points[1]];
            b5_temp_[2] = points_[tetras_[cur_check].points[2]];
            b5_temp_[3] = points_[tetras_[cur_check].points[3]];
            if(insphere(b5_temp_) < -0) {
                FindFlip(cur_check, to_flip, index, p_loc, other_point_loc);
            }
        }
        else {
            Tetrahedron const& CurTet = tetras_[cur_check];
            bool const FastEmpty = CurTet.isEmpty;
            if(delaunayFastMode_ == 2) {
                bool const RefEmpty = empty_tetras_.find(cur_check) != empty_tetras_.end();
                if(FastEmpty != RefEmpty) {
                    std::ostringstream Msg;
                    Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D isEmpty mismatch at tetra " << cur_check
                        << " fast=" << FastEmpty << " ref=" << RefEmpty;
                    throw std::runtime_error(Msg.str());
                }
            }
            if(FastEmpty)
                continue;
            size_t p_loc = 0;
            GetPointLocationInTetra(CurTet, index, p_loc);
            std::size_t to_flip = CurTet.neighbors[p_loc];
            if(to_flip == outside_neighbor_)
                continue;
            size_t other_point_loc = 0;
            GetOppositePoint(tetras_[to_flip], cur_check, other_point_loc);
            double const InSphereVal = EvalInsphere(
                points_[CurTet.points[0]],
                points_[CurTet.points[1]],
                points_[CurTet.points[2]],
                points_[CurTet.points[3]],
                points_[tetras_[to_flip].points[other_point_loc]]);
            if(InSphereVal < -0) {
                FindFlip(cur_check, to_flip, index, p_loc, other_point_loc);
            }
        }
    }
}

template <typename PointT>
std::size_t Delaunay3D<PointT>::Walk(std::size_t point, std::size_t first_guess)
{
    bool good = false;
    std::size_t cur_facet = first_guess;
    std::size_t counter = 0;
    b4_temp_[3] = points_[point];
    const std::size_t walkLimit = std::min<std::size_t>(100000, tetras_.size() + 1);
    while(!good) {
        ++counter;
        good = true;
        for(size_t i = 0; i < 4; ++i) {
            for(size_t j = 0; j < 3; j++)
                b4_temp_[j] = points_[tetras_[cur_facet].points[(i + j + 1) % 4]];
            int sign = 2 * static_cast<int>(i % 2) - 1;
            if((orient3d(b4_temp_) * sign) > 0) {
                good = false;
                size_t old_facet = cur_facet;
                cur_facet = tetras_[cur_facet].neighbors[i];
                if(cur_facet == outside_neighbor_) {
                    std::cout << "Walk wanted to goto outside neighbor" << std::endl;
                    std::cout << "Total of " << Norg_ << " points" << std::endl;
                    std::cout << "point " << point << " " << points_[point].x << " " << points_[point].y << " " << points_[point].z << " " << std::endl;
                    std::cout << "Big tetrahedron " << points_[Norg_].x << " " << points_[Norg_].y << " " << points_[Norg_].z << " " << std::endl;
                    std::cout << "Big tetrahedron " << points_[Norg_ + 1].x << " " << points_[Norg_ + 1].y << " " << points_[Norg_ + 1].z << " " << std::endl;
                    std::cout << "Big tetrahedron " << points_[Norg_ + 2].x << " " << points_[Norg_ + 2].y << " " << points_[Norg_ + 2].z << " " << std::endl;
                    std::cout << "Big tetrahedron " << points_[Norg_ + 3].x << " " << points_[Norg_ + 3].y << " " << points_[Norg_ + 3].z << " " << std::endl;
                    std::cout << "Came from face " << old_facet << std::endl;
                    for(size_t j = 0; j < 3; ++j)
                        std::cout << "point " << tetras_[old_facet].points[(i + static_cast<size_t>(j) + 1) % 4] << " " << b4_temp_[j].x << " " << b4_temp_[j].y << " " << b4_temp_[j].z << std::endl;
                    MadVoro::Exception::MadVoroException eo("Bad Walk");
                    throw eo;
                }
                break;
            }
        }
        if(counter >= walkLimit)
        {
            for(std::size_t tetraIdx = 0; tetraIdx < tetras_.size(); ++tetraIdx)
            {
                if(empty_tetras_.find(tetraIdx) != empty_tetras_.end())
                    continue;

                bool containsPoint = true;
                for(size_t i = 0; i < 4; ++i)
                {
                    for(size_t j = 0; j < 3; j++)
                        b4_temp_[j] = points_[tetras_[tetraIdx].points[(i + j + 1) % 4]];
                    int sign = 2 * static_cast<int>(i % 2) - 1;
                    if((orient3d(b4_temp_) * sign) > 0)
                    {
                        containsPoint = false;
                        break;
                    }
                }

                if(containsPoint)
                    return tetraIdx;
            }

            MadVoro::Exception::MadVoroException eo("Delaunay walk did not converge");
            eo.addEntry("point_index", point);
            eo.addEntry("first_guess", first_guess);
            throw eo;
        }
        // if (counter % 1000 == 0)
        //     std::cout << "[Walk] point=" << point << " steps=" << counter << std::endl;
    }
    return cur_facet;
}

template <typename PointT>
std::size_t Delaunay3D<PointT>::WalkFast(std::size_t point, std::size_t first_guess)
{
    PointT const& TargetPoint = points_[point];
    bool good = false;
    std::size_t cur_facet = first_guess;
    std::size_t prev_facet = outside_neighbor_;
    std::size_t counter = 0;
    const std::size_t walkLimit = std::min<std::size_t>(100000, tetras_.size() + 1);
    while(!good) {
        ++counter;
        good = true;
        std::size_t skipped_face = 4;
        Tetrahedron const& CurTet = tetras_[cur_facet];
        for(std::size_t i = 0; i < 4; ++i) {
            std::size_t const Neighbor = CurTet.neighbors[i];
            if(prev_facet != outside_neighbor_ && Neighbor == prev_facet) {
                skipped_face = i;
                continue;
            }
            int const sign = 2 * static_cast<int>(i % 2) - 1;
            double const orient = EvalOrient3d(
                points_[CurTet.points[(i + 1) % 4]],
                points_[CurTet.points[(i + 2) % 4]],
                points_[CurTet.points[(i + 3) % 4]],
                TargetPoint);
            if((orient * sign) > 0) {
                good = false;
                std::size_t const old_facet = cur_facet;
                cur_facet = Neighbor;
                if(cur_facet == outside_neighbor_) {
                    std::cout << "Walk wanted to goto outside neighbor" << std::endl;
                    std::cout << "Total of " << Norg_ << " points" << std::endl;
                    std::cout << "point " << point << " " << TargetPoint.x << " " << TargetPoint.y << " "
                              << TargetPoint.z << " " << std::endl;
                    for(std::size_t k = 0; k < 4; ++k)
                        std::cout << "Big tetrahedron " << points_[Norg_ + k].x << " " << points_[Norg_ + k].y << " "
                                  << points_[Norg_ + k].z << " " << std::endl;
                    std::cout << "Came from face " << old_facet << std::endl;
                    for(std::size_t j = 0; j < 3; ++j) {
                        PointT const& Vertex = points_[tetras_[old_facet].points[(i + j + 1) % 4]];
                        std::cout << "point " << tetras_[old_facet].points[(i + j + 1) % 4] << " "
                                  << Vertex.x << " " << Vertex.y << " " << Vertex.z << std::endl;
                    }
                    MadVoro::Exception::MadVoroException eo("Bad Walk");
                    throw eo;
                }
                prev_facet = old_facet;
                break;
            }
        }
        // Verify the skipped entry face once before returning so a degenerate/folded tetrahedron can never be
        // accepted falsely.
        if(good && skipped_face < 4) {
            int const sign = 2 * static_cast<int>(skipped_face % 2) - 1;
            double const orient = EvalOrient3d(
                points_[CurTet.points[(skipped_face + 1) % 4]],
                points_[CurTet.points[(skipped_face + 2) % 4]],
                points_[CurTet.points[(skipped_face + 3) % 4]],
                TargetPoint);
            if((orient * sign) > 0) {
                good = false;
                cur_facet = CurTet.neighbors[skipped_face];
                if(cur_facet == outside_neighbor_) {
                    MadVoro::Exception::MadVoroException eo("Bad Walk");
                    throw eo;
                }
                prev_facet = outside_neighbor_;
            }
        }
        if(counter >= walkLimit) {
            for(std::size_t tetraIdx = 0; tetraIdx < tetras_.size(); ++tetraIdx) {
                bool const FastEmpty = tetras_[tetraIdx].isEmpty;
                if(delaunayFastMode_ == 2) {
                    bool const RefEmpty = empty_tetras_.find(tetraIdx) != empty_tetras_.end();
                    if(FastEmpty != RefEmpty) {
                        std::ostringstream Msg;
                        Msg << "MADVORO_VERIFY_MISMATCH: Delaunay3D Walk fallback isEmpty mismatch at tetra "
                            << tetraIdx << " fast=" << FastEmpty << " ref=" << RefEmpty;
                        throw std::runtime_error(Msg.str());
                    }
                }
                if(FastEmpty)
                    continue;
                Tetrahedron const& Cand = tetras_[tetraIdx];
                bool containsPoint = true;
                for(std::size_t i = 0; i < 4; ++i) {
                    int const sign = 2 * static_cast<int>(i % 2) - 1;
                    double const orient = EvalOrient3d(
                        points_[Cand.points[(i + 1) % 4]],
                        points_[Cand.points[(i + 2) % 4]],
                        points_[Cand.points[(i + 3) % 4]],
                        TargetPoint);
                    if((orient * sign) > 0) {
                        containsPoint = false;
                        break;
                    }
                }
                if(containsPoint)
                    return tetraIdx;
            }
            MadVoro::Exception::MadVoroException eo("Delaunay walk did not converge");
            eo.addEntry("point_index", point);
            eo.addEntry("first_guess", first_guess);
            throw eo;
        }
    }
    return cur_facet;
}

template <typename PointT>
void Delaunay3D<PointT>::flip14(std::size_t point, std::size_t tetra)
{
    Tetrahedron toadd;
    std::array<std::size_t, 3> Nloc;
    bool cleared_empty = false;
    if(empty_tetras_.size() > 3) {
        cleared_empty = true;
        for(size_t i = 0; i < 3; i++) {
            Nloc[i] = *empty_tetras_.begin();
            empty_tetras_.erase(empty_tetras_.begin());
        }
    }
    else {
        size_t Ntet = tetras_.size();
        for(size_t i = 0; i < 3; i++)
            Nloc[i] = Ntet + i;
    }

    toadd.neighbors[0] = Nloc[1];
    toadd.neighbors[1] = Nloc[2];
    toadd.neighbors[2] = tetras_[tetra].neighbors[0];
    toadd.neighbors[3] = tetra;
    toadd.points[0] = tetras_[tetra].points[1];
    toadd.points[1] = tetras_[tetra].points[2];
    toadd.points[2] = point;
    toadd.points[3] = tetras_[tetra].points[3];

    // mark tetras as new (need to be checked)
    toadd.checkBig = true;
    toadd.newTetra = true;
    toadd.isEmpty = false;

    if(toadd.neighbors[2] != outside_neighbor_) {
        size_t temploc = toadd.neighbors[2];
        size_t loctemp = 0;
        GetOppositePoint(tetras_[temploc], tetra, loctemp);
        tetras_[toadd.neighbors[2]].neighbors[loctemp] = Nloc[0];
    }
    if(!cleared_empty) {
        newTetras_.push_back(tetras_.size());
        tetras_.push_back(toadd);
        tetraCenterValid_.push_back(0);
    }
    else {
        newTetras_.push_back(Nloc[0]);
        tetras_[Nloc[0]] = toadd;
        InvalidateTetraCenter(Nloc[0]);
    }

    toadd.neighbors[0] = Nloc[0];
    toadd.neighbors[1] = Nloc[2];
    toadd.neighbors[2] = tetra;
    toadd.neighbors[3] = tetras_[tetra].neighbors[1];
    toadd.points[0] = tetras_[tetra].points[0];
    toadd.points[1] = tetras_[tetra].points[2];
    toadd.points[2] = tetras_[tetra].points[3];
    toadd.points[3] = point;
    if(toadd.neighbors[3] != outside_neighbor_) {
        size_t loctemp = 0;
        GetOppositePoint(tetras_[toadd.neighbors[3]], tetra, loctemp);
        tetras_[toadd.neighbors[3]].neighbors[loctemp] = Nloc[1];
    }
    if(!cleared_empty) {
        if(tetras_[tetra].newTetra) {
            newTetras_.push_back(tetras_.size());
        }
        tetras_.push_back(toadd);
        tetraCenterValid_.push_back(0);
    }
    else {
        if(tetras_[tetra].newTetra) {
            newTetras_.push_back(Nloc[1]);
        }
        tetras_[Nloc[1]] = toadd;
        InvalidateTetraCenter(Nloc[1]);
    }

    toadd.neighbors[0] = Nloc[0];
    toadd.neighbors[1] = tetra;
    toadd.neighbors[2] = Nloc[1];
    toadd.neighbors[3] = tetras_[tetra].neighbors[2];
    toadd.points[0] = tetras_[tetra].points[0];
    toadd.points[1] = tetras_[tetra].points[3];
    toadd.points[2] = tetras_[tetra].points[1];
    toadd.points[3] = point;
    if(toadd.neighbors[3] != outside_neighbor_) {
        size_t loctemp = 0;
        GetOppositePoint(tetras_[toadd.neighbors[3]], tetra, loctemp);
        tetras_[toadd.neighbors[3]].neighbors[loctemp] = Nloc[2];
    }
    if(!cleared_empty) {
        if(tetras_[tetra].newTetra) {
            newTetras_.push_back(tetras_.size());
        }
        tetras_.push_back(toadd);
        tetraCenterValid_.push_back(0);
    }
    else {
        if(tetras_[tetra].newTetra) {
            newTetras_.push_back(Nloc[2]);
        }
        tetras_[Nloc[2]] = toadd;
        InvalidateTetraCenter(Nloc[2]);
    }

    if(!tetras_[tetra].newTetra) {
        changed_tetras_.push_back({tetra, tetras_[tetra]});
    }

    tetras_[tetra].neighbors[0] = Nloc[0];
    tetras_[tetra].neighbors[1] = Nloc[1];
    tetras_[tetra].neighbors[2] = Nloc[2];
    tetras_[tetra].points[3] = point;

    // mark tetras as new (need to be checked)
    tetras_[tetra].checkBig = true;
    tetras_[tetra].newTetra = true;
    tetras_[tetra].isEmpty = false;
    InvalidateTetraCenter(tetra);
    newTetras_.push_back(tetra);

    to_check_.push_back(tetra);
    to_check_.push_back(Nloc[0]);
    to_check_.push_back(Nloc[1]);
    to_check_.push_back(Nloc[2]);
#ifdef runcheks
    for(std::size_t i = 0; i < 4; ++i)
        b4_temp_[i] = points_[tetras_[tetras_.size() - 1].points[i]];
    assert(orient3d(b4_temp_) <= 0);
    for(std::size_t i = 0; i < 4; ++i)
        b4_temp_[i] = points_[tetras_[tetras_.size() - 2].points[i]];
    assert(orient3d(b4_temp_) <= 0);
    for(std::size_t i = 0; i < 4; ++i)
        b4_temp_[i] = points_[tetras_[tetras_.size() - 3].points[i]];
    assert(orient3d(b4_temp_) <= 0);
    for(std::size_t i = 0; i < 4; ++i)
        b4_temp_[i] = points_[tetras_[tetra].points[i]];
    assert(orient3d(b4_temp_) <= 0);
#endif
}

template <typename PointT>
bool Delaunay3D<PointT>::CheckCorrect(void)
{
    std::size_t Ntetra = tetras_.size();

    for(std::size_t i = 0; i < Ntetra; ++i) {
        if(empty_tetras_.find(i) != empty_tetras_.end())
            continue;
        Tetrahedron const& T = tetras_[i];
        b5_temp_[0] = points_[T.points[0]];
        b5_temp_[1] = points_[T.points[1]];
        b5_temp_[2] = points_[T.points[2]];
        b5_temp_[3] = points_[T.points[3]];
        for(std::size_t j = 0; j < 4; ++j) {
            // Check same neighbors
            if(T.neighbors[j] != outside_neighbor_) {
                size_t loctemp = 4;
                GetOppositePoint(tetras_[T.neighbors[j]], i, loctemp);
                if(loctemp >= 4)
                    throw MadVoro::Exception::MadVoroException("bad loctemp CheckCorrect");
                std::size_t other = 4;
                GetOppositePoint(tetras_[T.neighbors[j]], i, other);
                if(other >= 4)
                    throw MadVoro::Exception::MadVoroException("bad other CheckCorrect");
                b5_temp_[4] = points_[tetras_[T.neighbors[j]].points[other]];
                if((insphere(b5_temp_) < 0))
                    throw MadVoro::Exception::MadVoroException("bad insphere CheckCorrect");
            }
        }
    }
    return true;
}

template <typename PointT>
void Delaunay3D<PointT>::Clean(void)
{
    tetras_.clear();
    points_.clear();
    empty_tetras_.clear();
    changed_tetras_.clear();
    newTetras_.clear();
    tetraCenterValid_.clear();
    bigTetraPlanesValid_ = false;
}

template <typename PointT>
void Delaunay3D<PointT>::ReleaseMemory(void)
{
    Clean();
    ContainerOps::release_container_memory(tetras_);
    ContainerOps::release_container_memory(points_);
    ContainerOps::release_container_memory(empty_tetras_);
    ContainerOps::release_container_memory(changed_tetras_);
    ContainerOps::release_container_memory(newTetras_);
    ContainerOps::release_container_memory(tetraCenterValid_);
}

} // namespace MadVoro

#endif //DELAUNAY3D_HPP
