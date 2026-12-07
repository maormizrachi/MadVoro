#ifndef PREDICATES3D_HPP
#define PREDICATES3D_HPP 1

#include <array>
#include <cmath>
#include "Predicates3D_internal.hpp"

namespace MadVoro {

template <typename PointT>
double orient3d(std::array<PointT, 4> const& points)
{
	double adx, bdx, cdx, ady, bdy, cdy, adz, bdz, cdz;
	double bdxcdy, cdxbdy, cdxady, adxcdy, adxbdy, bdxady;
	double det;
	double permanent, errbound;

	adx = points[0].x - points[3].x;
	bdx = points[1].x - points[3].x;
	cdx = points[2].x - points[3].x;
	ady = points[0].y - points[3].y;
	bdy = points[1].y - points[3].y;
	cdy = points[2].y - points[3].y;
	adz = points[0].z - points[3].z;
	bdz = points[1].z - points[3].z;
	cdz = points[2].z - points[3].z;

	bdxcdy = bdx * cdy;
	cdxbdy = cdx * bdy;

	cdxady = cdx * ady;
	adxcdy = adx * cdy;

	adxbdy = adx * bdy;
	bdxady = bdx * ady;

	det = adz * (bdxcdy - cdxbdy)
		+ bdz * (cdxady - adxcdy)
		+ cdz * (adxbdy - bdxady);
	if(lattice_predicate_covers(points))
		return det;

	permanent = (std::abs(bdxcdy) + std::abs(cdxbdy)) * std::abs(adz)
		+ (std::abs(cdxady) + std::abs(adxcdy)) * std::abs(bdz)
		+ (std::abs(adxbdy) + std::abs(bdxady)) * std::abs(cdz);
	errbound = o3derrboundA * permanent;
	if ((det > errbound) || (-det > errbound)) {
		return det;
	}

#ifdef MADVORO_USE_EXACT_INTEGER_FALLBACK
	double integerResult = 0;
	if(orient3d_lattice_exact(points, integerResult))
		return integerResult;
#endif
	return orient3dadapt(points, permanent);
}

template <typename PointT>
double insphere(std::array<PointT, 5> const& points)
{
	double pa[3], pb[3], pc[3], pd[3], pe[3];
	pa[0] = points[0].x;
	pa[1] = points[0].y;
	pa[2] = points[0].z;
	pb[0] = points[1].x;
	pb[1] = points[1].y;
	pb[2] = points[1].z;
	pc[0] = points[2].x;
	pc[1] = points[2].y;
	pc[2] = points[2].z;
	pd[0] = points[3].x;
	pd[1] = points[3].y;
	pd[2] = points[3].z;
	pe[0] = points[4].x;
	pe[1] = points[4].y;
	pe[2] = points[4].z;
	return insphere(pa, pb, pc, pd, pe);
}

template <typename PointT>
inline bool LatticePredicateCovers4(PointT const& pa, PointT const& pb,
                                    PointT const& pc, PointT const& pd)
{
	LatticePredicateState const& state = lattice_predicate_state();
	if(!state.active)
		return false;
	auto const InBounds = [&state](PointT const& p)
	{
		return !(p.x < state.minX || p.x > state.maxX ||
		         p.y < state.minY || p.y > state.maxY ||
		         p.z < state.minZ || p.z > state.maxZ);
	};
	return InBounds(pa) && InBounds(pb) && InBounds(pc) && InBounds(pd);
}

template <typename PointT>
inline bool LatticePredicateCovers5(PointT const& pa, PointT const& pb, PointT const& pc,
                                    PointT const& pd, PointT const& pe)
{
	LatticePredicateState const& state = lattice_predicate_state();
	if(!state.active)
		return false;
	auto const InBounds = [&state](PointT const& p)
	{
		return !(p.x < state.minX || p.x > state.maxX ||
		         p.y < state.minY || p.y > state.maxY ||
		         p.z < state.minZ || p.z > state.maxZ);
	};
	return InBounds(pa) && InBounds(pb) && InBounds(pc) && InBounds(pd) && InBounds(pe);
}

// Direct-reference exact Shewchuk orient3d fast filter: zero array copies on the fast path,
// exact statement-for-statement FP order matching orient3d(std::array<PointT, 4> const&).
template <typename PointT>
inline double orient3d_direct(PointT const& pa, PointT const& pb, PointT const& pc, PointT const& pd)
{
	double const adx = pa.x - pd.x;
	double const bdx = pb.x - pd.x;
	double const cdx = pc.x - pd.x;
	double const ady = pa.y - pd.y;
	double const bdy = pb.y - pd.y;
	double const cdy = pc.y - pd.y;
	double const adz = pa.z - pd.z;
	double const bdz = pb.z - pd.z;
	double const cdz = pc.z - pd.z;

	double const bdxcdy = bdx * cdy;
	double const cdxbdy = cdx * bdy;

	double const cdxady = cdx * ady;
	double const adxcdy = adx * cdy;

	double const adxbdy = adx * bdy;
	double const bdxady = bdx * ady;

	double const det = adz * (bdxcdy - cdxbdy)
		+ bdz * (cdxady - adxcdy)
		+ cdz * (adxbdy - bdxady);
	if(LatticePredicateCovers4(pa, pb, pc, pd))
		return det;

	double const permanent = (std::abs(bdxcdy) + std::abs(cdxbdy)) * std::abs(adz)
		+ (std::abs(cdxady) + std::abs(adxcdy)) * std::abs(bdz)
		+ (std::abs(adxbdy) + std::abs(bdxady)) * std::abs(cdz);
	double const errbound = o3derrboundA * permanent;
	if((det > errbound) || (-det > errbound))
		return det;

	std::array<PointT, 4> const points = {pa, pb, pc, pd};
#ifdef MADVORO_USE_EXACT_INTEGER_FALLBACK
	double integerResult = 0;
	if(orient3d_lattice_exact(points, integerResult))
		return integerResult;
#endif
	return orient3dadapt(points, permanent);
}

// Direct-reference exact Shewchuk insphere fast filter: zero array copies on the fast path,
// exact statement-for-statement FP order matching insphere(std::array<PointT, 5> const&).
template <typename PointT>
inline double insphere_direct(PointT const& pa, PointT const& pb, PointT const& pc,
                              PointT const& pd, PointT const& pe)
{
	double const aex = pa.x - pe.x;
	double const bex = pb.x - pe.x;
	double const cex = pc.x - pe.x;
	double const dex = pd.x - pe.x;
	double const aey = pa.y - pe.y;
	double const bey = pb.y - pe.y;
	double const cey = pc.y - pe.y;
	double const dey = pd.y - pe.y;
	double const aez = pa.z - pe.z;
	double const bez = pb.z - pe.z;
	double const cez = pc.z - pe.z;
	double const dez = pd.z - pe.z;

	double const aexbey = aex * bey;
	double const bexaey = bex * aey;
	double const ab = aexbey - bexaey;
	double const bexcey = bex * cey;
	double const cexbey = cex * bey;
	double const bc = bexcey - cexbey;
	double const cexdey = cex * dey;
	double const dexcey = dex * cey;
	double const cd = cexdey - dexcey;
	double const dexaey = dex * aey;
	double const aexdey = aex * dey;
	double const da = dexaey - aexdey;

	double const aexcey = aex * cey;
	double const cexaey = cex * aey;
	double const ac = aexcey - cexaey;
	double const bexdey = bex * dey;
	double const dexbey = dex * bey;
	double const bd = bexdey - dexbey;

	double const abc = aez * bc - bez * ac + cez * ab;
	double const bcd = bez * cd - cez * bd + dez * bc;
	double const cda = cez * da + dez * ac + aez * cd;
	double const dab = dez * ab + aez * bd + bez * da;

	double const alift = aex * aex + aey * aey + aez * aez;
	double const blift = bex * bex + bey * bey + bez * bez;
	double const clift = cex * cex + cey * cey + cez * cez;
	double const dlift = dex * dex + dey * dey + dez * dez;

	double const det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);
	if(LatticePredicateCovers5(pa, pb, pc, pd, pe))
		return det;

	double const aezplus = std::abs(aez);
	double const bezplus = std::abs(bez);
	double const cezplus = std::abs(cez);
	double const dezplus = std::abs(dez);
	double const aexbeyplus = std::abs(aexbey);
	double const bexaeyplus = std::abs(bexaey);
	double const bexceyplus = std::abs(bexcey);
	double const cexbeyplus = std::abs(cexbey);
	double const cexdeyplus = std::abs(cexdey);
	double const dexceyplus = std::abs(dexcey);
	double const dexaeyplus = std::abs(dexaey);
	double const aexdeyplus = std::abs(aexdey);
	double const aexceyplus = std::abs(aexcey);
	double const cexaeyplus = std::abs(cexaey);
	double const bexdeyplus = std::abs(bexdey);
	double const dexbeyplus = std::abs(dexbey);
	double const permanent = ((cexdeyplus + dexceyplus) * bezplus
		+ (dexbeyplus + bexdeyplus) * cezplus
		+ (bexceyplus + cexbeyplus) * dezplus)
		* alift
		+ ((dexaeyplus + aexdeyplus) * cezplus
			+ (aexceyplus + cexaeyplus) * dezplus
			+ (cexdeyplus + dexceyplus) * aezplus)
		* blift
		+ ((aexbeyplus + bexaeyplus) * dezplus
			+ (bexdeyplus + dexbeyplus) * aezplus
			+ (dexaeyplus + aexdeyplus) * bezplus)
		* clift
		+ ((bexceyplus + cexbeyplus) * aezplus
			+ (cexaeyplus + aexceyplus) * bezplus
			+ (aexbeyplus + bexaeyplus) * cezplus)
		* dlift;
	double const errbound = isperrboundA * permanent;
	if((det > errbound) || (-det > errbound))
		return det;

	double a[3] = {pa.x, pa.y, pa.z};
	double b[3] = {pb.x, pb.y, pb.z};
	double c[3] = {pc.x, pc.y, pc.z};
	double d[3] = {pd.x, pd.y, pd.z};
	double e[3] = {pe.x, pe.y, pe.z};
#ifdef MADVORO_USE_EXACT_INTEGER_FALLBACK
	double integerResult = 0;
	if(insphere_lattice_exact(a, b, c, d, e, integerResult))
		return integerResult;
#endif
	return insphereadapt(a, b, c, d, e, permanent);
}

} // namespace MadVoro

#endif // PREDICATES3D_HPP
