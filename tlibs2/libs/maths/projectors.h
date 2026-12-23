/**
 * tlibs2 maths library -- projection operators
 * @author Tobias Weber <tobias.weber@tum.de>, <tweber@ill.fr>
 * @date 2015 - 2026
 * @license GPLv3, see 'LICENSE' file
 *
 * @note this file is based on code from my following projects:
 *         - "mathlibs" (https://github.com/t-weber/mathlibs),
 *         - "geo" (https://github.com/t-weber/geo),
 *         - "misc" (https://github.com/t-weber/misc).
 *         - "magtools" (https://github.com/t-weber/magtools).
 *         - "tlibs" (https://github.com/t-weber/tlibs).
 *
 * @desc for the references, see the 'LITERATURE' file
 *
 * ----------------------------------------------------------------------------
 * tlibs2
 * Copyright (C) 2017-2026  Tobias WEBER (Institut Laue-Langevin (ILL),
 *                          Grenoble, France).
 * tlibs1
 * Copyright (C) 2015-2017  Tobias WEBER (Technische Universitaet Muenchen
 *                          (TUM), Garching, Germany).
 * "magtools", "geo", "misc", and "mathlibs" projects
 * Copyright (C) 2017-2022  Tobias WEBER (privately developed).
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 * ----------------------------------------------------------------------------
 */

#ifndef __TLIBS2_MATHS_PROJ_H__
#define __TLIBS2_MATHS_PROJ_H__

#include <cmath>
#include <tuple>
#include <vector>
#include <initializer_list>

#include "decls.h"



namespace tl2 {
// ----------------------------------------------------------------------------
// cartesion projection operators
// ----------------------------------------------------------------------------

/**
 * matrix to project onto vector: P = |v><v|
 * from: |x'> = <v|x> * |v> = |v><v|x> = |v><v| * |x>
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_mat, class t_vec>
t_mat projector(const t_vec& vec, bool is_normalised = true)
requires is_vec<t_vec> && is_mat<t_mat>
{
	if(is_normalised)
	{
		return tl2::outer<t_mat, t_vec>(vec, vec);
	}
	else
	{
		const auto len = tl2::norm<t_vec>(vec, false);
		return tl2::outer<t_mat, t_vec>(vec, vec) / len;
	}
}


/**
 * project vec1 onto vec2
 *
 * proj_op = |vec2><vec2¦/ len(vec2)^2,  len(vec2) = sqrt(<vec2|vec2>)
 * proj = proj_op * vec1 = |vec2> * <vec2|vec1> / <vec2|vec2>
 *
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_vec, class t_real = typename t_vec::value_type>
t_real project_param(const t_vec& vec, const t_vec& vecProj, bool is_normalised = true)
requires is_vec<t_vec>
{
	if(is_normalised)
	{
		return tl2::inner<t_vec>(vecProj, vec);
	}
	else
	{
		const auto len2 = tl2::norm<t_vec>(vecProj, false);
		return tl2::inner<t_vec>(vecProj, vec) / len2;
	}
}


/**
 * project vec1 onto vec2
 *
 * proj_op = |vec2><vec2| / len(vec2)^2,  len(vec2) = sqrt(<vec2|vec2>)
 * proj = proj_op * vec1 = |vec2> * <vec2|vec1> / <vec2|vec2>
 *
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_vec>
t_vec project(const t_vec& vec, const t_vec& vecProj, bool is_normalised = true)
requires is_vec<t_vec>
{
	using t_real = typename t_vec::value_type;
	return project_param<t_vec, t_real>(vec, vecProj, is_normalised) * vecProj;
}


/**
 * project vector vec onto another vector vecProj
 * don't multiply with direction vector
 *
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_vec, class t_real = typename t_vec::value_type>
t_real project_scalar(const t_vec& vec, const t_vec& vecProj, bool is_normalised = true)
requires is_vec<t_vec>
{
	if(is_normalised)
	{
		return tl2::inner<t_vec>(vecProj, vec);
	}
	else
	{
		const auto len = tl2::norm<t_vec>(vecProj);
		return tl2::inner<t_vec>(vecProj, vec) / len;
	}
}


/**
 * project vector vec onto the line lineOrigin + lam*lineDir
 * (shifts line to go through origin, calculate projection and shift back)
 * @returns [closest point, distance, projection parameter]
 *
 * @see https://de.wikipedia.org/wiki/Lot_(Mathematik)
 */
template<class t_vec, class t_real = typename t_vec::value_type>
std::tuple<t_vec, t_real, t_real> project_line(const t_vec& vec,
	const t_vec& lineOrigin, const t_vec& _lineDir, bool is_normalised = true)
requires is_vec<t_vec>
{
	const t_real lenDir = is_normalised ? t_real(1) : norm<t_vec>(_lineDir);
	const t_vec lineDir = _lineDir / lenDir;
	const t_vec ptShifted = vec - lineOrigin;

	const t_real paramProj = project_scalar<t_vec, t_real>(ptShifted, lineDir, true);
	const t_vec ptProj = paramProj * lineDir;

	const t_vec ptNearest = lineOrigin + ptProj;
	const t_real dist = norm<t_vec>(vec - ptNearest);
	return std::make_tuple(std::move(ptNearest), dist, paramProj);
}


/**
 * distance between point and line
 * @see (Arens 2015), p. 711
 */
template<class t_vec, class t_real = typename t_vec::value_type>
t_real dist_pt_line(const t_vec& pt,
	const t_vec& linePt1, const t_vec& linePt2,
	bool bLineIsInfinite = true)
requires is_vec<t_vec>
{
	const std::size_t dim = linePt1.size();

	const t_vec lineDir = linePt2 - linePt1;
	const auto [nearestPt, dist, paramProj] =
		project_line<t_vec>(pt, linePt1, lineDir, false);


	// get point component with max. difference
	t_real diff = -1.;
	std::size_t compidx = 0;
	for(std::size_t i = 0; i < dim; ++i)
	{
		t_real newdiff = std::abs(linePt2[i] - linePt1[i]);
		if(newdiff > diff)
		{
			diff = newdiff;
			compidx = i;
		}
	}


	t_real t = (nearestPt[compidx]-linePt1[compidx]) / (linePt2[compidx]-linePt1[compidx]);
	if(bLineIsInfinite || (t>=t_real{0} && t<=t_real{1}))
	{
		// projection is on line -> use distance between point and projection
		return dist;
	}
	else
	{
		// projection is not on line -> use distance between point and closest line end point
		if(std::abs(t-t_real{0}) < std::abs(t-t_real{1}))
			return norm<t_vec>(linePt1 - pt);
		else
			return norm<t_vec>(linePt2 - pt);
	}
}


/**
 * matrix to project onto orthogonal complement (plane perpendicular to vector): P = 1-|v><v|
 * from completeness relation: 1 = sum_i |v_i><v_i| = |x><x| + |y><y| + |z><z|
 *
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_mat, class t_vec>
t_mat ortho_projector(const t_vec& vec, bool is_normalised = true)
requires is_vec<t_vec> && is_mat<t_mat>
{
	const std::size_t size = vec.size();
	return unit<t_mat>(size) -
		tl2::projector<t_mat, t_vec>(vec, is_normalised);
}


/**
 * matrix to mirror on plane perpendicular to vector: P = 1 - 2*|v><v|
 * subtracts twice its projection onto the plane normal from the vector
 *
 * @see (Arens 2015), p. 710
 */
template<class t_mat, class t_vec>
t_mat ortho_mirror_op(const t_vec& vec, bool is_normalised = true)
requires is_vec<t_vec> && is_mat<t_mat>
{
	using T = typename t_vec::value_type;
	const std::size_t size = vec.size();

	return unit<t_mat>(size) -
		T(2)*tl2::projector<t_mat, t_vec>(vec, is_normalised);
}


/**
 * matrix to mirror [a, b, c, ...] into, e.g.,  [a, b', 0, 0]
 * @see (Scarpino 2011), p. 268
 */
template<class t_mat, class t_vec>
t_mat ortho_mirror_zero_op(const t_vec& vec, std::size_t row)
requires is_vec<t_vec> && is_mat<t_mat>
{
	using T = typename t_vec::value_type;
	const std::size_t N = vec.size();

	t_vec vecSub = zero<t_vec>(N);
	for(std::size_t i = 0; i < row; ++i)
		vecSub[i] = vec[i];

	// norm of rest vector
	T n = T(0);
	for(std::size_t i = row; i < N; ++i)
		n += vec[i]*vec[i];

	vecSub[row] = std::sqrt(n);
	if(std::real(vec[row]) < T(0))
		vecSub[row] = -vecSub[row];

	const t_vec vecOp = vec - vecSub;
	const auto vecOp_size = vecOp.size();

	// nothing to do -> return unit matrix
	if(equals_0<t_vec>(vecOp))
		return unit<t_mat>(vecOp_size, vecOp_size);

	return ortho_mirror_op<t_mat, t_vec>(vecOp, false);
}


/**
 * project vector vec onto plane through the origin and perpendicular to vector vecNorm
 * (e.g. used to calculate magnetic interaction vector M_perp)
 *
 * @see (Stoecker 1999), Chapter "Analytische Geometrie"
 */
template<class t_vec>
t_vec ortho_project(const t_vec& vec, const t_vec& vecNorm, bool is_normalised = true)
requires is_vec<t_vec>
{
	return vec - tl2::project<t_vec>(vec, vecNorm, is_normalised);
}


/**
 * project vector vec onto plane perpendicular to vector vecNorm with distance d
 * vecNorm has to be normalised and plane in Hessian form: x*vecNorm = d
 *
 * @see (Stoecker 1999), Chapter "Analytische Geometrie"
 */
template<class t_vec>
t_vec ortho_project_plane(const t_vec& vec,
	const t_vec& vecNorm, typename t_vec::value_type d)
requires is_vec<t_vec>
{
	// project onto plane through origin
	t_vec vecProj0 = ortho_project<t_vec>(vec, vecNorm, true);
	// add distance of plane to origin
	return vecProj0 + d*vecNorm;
}


/**
 * mirror a vector on a plane perpendicular to vector vecNorm with distance d
 * vecNorm has to be normalised and plane in Hessian form: x*vecNorm = d
 * @see (Arens 2015), p. 710
 */
template<class t_vec>
t_vec ortho_mirror_plane(const t_vec& vec,
	const t_vec& vecNorm, typename t_vec::value_type d)
requires is_vec<t_vec>
{
	using T = typename t_vec::value_type;

	t_vec vecProj = ortho_project_plane<t_vec>(vec, vecNorm, d);
	return vec - T(2)*(vec - vecProj);
}


/**
 * find orthonormal substitute basis for vector space (Gram-Schmidt algo)
 * remove orthogonal projections to all other basis vectors: |i'> = (1 - sum_{j<i} |j><j|) |i>
 *
 * @see https://en.wikipedia.org/wiki/Gram%E2%80%93Schmidt_process
 * @see (Arens 2015), p. 744
 */
template<class t_vec,
	template<class...> class t_cont_in = std::initializer_list,
	template<class...> class t_cont_out = std::vector>
t_cont_out<t_vec> orthonorm_sys(const t_cont_in<t_vec>& sys)
requires is_vec<t_vec>
{
	t_cont_out<t_vec> newsys;
	newsys.reserve(sys.size());

	for(const t_vec& vecSys : sys)
	{
		t_vec vecOrthoProj = vecSys;

		// subtract projections to other basis vectors
		for(const t_vec& vecNewSys : newsys)
			vecOrthoProj -= project<t_vec>(vecSys, vecNewSys, true);

		// normalise
		vecOrthoProj /= norm<t_vec>(vecOrthoProj);
		newsys.emplace_back(std::move(vecOrthoProj));
	}

	return newsys;
}


/**
 * find orthonormal substitute basis for vector space (Gram-Schmidt algo)
 * remove orthogonal projections to all other basis vectors: |i'> = (1 - sum_{j<i} |j><j|) |i>
 *
 * @see https://en.wikipedia.org/wiki/Gram%E2%80%93Schmidt_process
 * @see (Arens 2015), p. 744
 */
template<class t_mat, class t_vec>
t_mat orthonorm_sys(const t_mat& sys, bool use_col = true)
requires is_mat<t_mat> && is_vec<t_vec>
{
	using size_t = decltype(sys.size1());
	const size_t sys_size2 = sys.size2();
	t_mat newsys = sys;

	for(size_t colidx = 0; colidx < sys_size2; ++colidx)
	{
		t_vec vecSys;
		if(use_col)
			vecSys = col<t_mat, t_vec>(sys, colidx);
		else
			vecSys = row<t_mat, t_vec>(sys, colidx);
		t_vec vecOrthoProj = vecSys;

		// subtract projections to other basis vectors
		for(size_t colidx2 = 0; colidx2 < colidx; ++colidx2)
		{
			t_vec vecNewSys;
			if(use_col)
				vecNewSys = col<t_mat, t_vec>(newsys, colidx2);
			else
				vecNewSys = row<t_mat, t_vec>(newsys, colidx2);
			vecOrthoProj -= project<t_vec>(vecSys, vecNewSys, true);
		}

		// normalise
		vecOrthoProj /= norm<t_vec>(vecOrthoProj);

		if(use_col)
			set_col<t_mat, t_vec>(newsys, vecOrthoProj, colidx);
		else
			set_row<t_mat, t_vec>(newsys, vecOrthoProj, colidx);
	}

	return newsys;
}
// ----------------------------------------------------------------------------




// ----------------------------------------------------------------------------
// non-cartesion projection operators
// ----------------------------------------------------------------------------

/**
 * matrix to project onto vector: P = |v><v|
 * from: |x'> = <v|x> * |v> = |v><v|x> = |v><v| * |x>
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_mat, class t_vec>
t_mat projector(const t_mat& metric_co, const t_vec& vec_contra, bool is_normalised = true)
requires is_vec<t_vec> && is_mat<t_mat>
{
	if(is_normalised)
	{
		return tl2::outer<t_mat, t_vec>(metric_co, vec_contra, vec_contra);
	}
	else
	{
		const auto len = tl2::norm<t_mat, t_vec>(metric_co, vec_contra, false);
		return tl2::outer<t_mat, t_vec>(metric_co, vec_contra, vec_contra) / len;
	}
}



/**
 * matrix to project onto orthogonal complement (plane perpendicular to vector): P = 1-|v><v|
 * from completeness relation: 1 = sum_i |v_i><v_i| = |x><x| + |y><y| + |z><z|
 *
 * @see (Arens 2015), p. 814 for the projection tensor
 */
template<class t_mat, class t_vec>
t_mat ortho_projector(const t_mat& metric_or_B_co, const t_vec& vec_contra,
	bool is_normalised = true, bool is_metric = true)
requires is_vec<t_vec> && is_mat<t_mat>
{
	const std::size_t size = vec_contra.size();
	return unit<t_mat>(size) -
		tl2::projector<t_mat, t_vec>(
		  is_metric ? metric_or_B_co : metric<t_mat>(metric_or_B_co),
			vec_contra, is_normalised);
}
// ----------------------------------------------------------------------------

}

#endif
