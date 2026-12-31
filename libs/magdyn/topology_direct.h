/**
 * magnetic dynamics -- direct, naive implementation of the topological calculations
 * @author Tobias Weber <tweber@ill.fr>
 * @date November 2024
 * @license GPLv3, see 'LICENSE' file
 *
 * References:
 *  - (McClarty 2022) P. A. McClarty, Annu. Rev. Condens. Matter Phys. 13, 171–90 (2022)
 *                    https://doi.org/10.1146/annurev-conmatphys-031620-104715
 *  - (Nakamura 2024) M. Nakamura and S. Masuda, Phys. Rev. B 110, 075144 (2024)
 *                    https://doi.org/10.1103/PhysRevB.110.075144
 *                    https://doi.org/10.48550/arXiv.2401.12674
 *  - (Fukui 2005) T. Fukui, et al., J . Phys. Soc. Jpn. 74, pp. 1674-1677 (2005)
 *                 https://doi.org/10.1143/jpsj.74.1674
 *                 https://doi.org/10.48550/arXiv.cond-mat/0503172
 *  - (Colpa 1978) J. H. P. Colpa, Physica 93A 327-353 (1978)
 *                 https://doi.org/10.1016/0378-4371(78)90160-7
 *  - (Naidu 2011) A. R. Naidu (2011), https://arxiv.org/abs/1105.3571
 *  - (Matsumoto 2011) R. Matsumoto and S. Murakami, Phys. Rev. B 84, 184406 (2011)
 *                     https://doi.org/10.1103/PhysRevB.84.184406
 *                     https://doi.org/10.48550/arXiv.1106.1987
 *  - (Matsumoto 2014) R. Matsumoto, et al., Phys. Rev. B 89, 054420 (2014)
 *                     https://doi.org/10.1103/PhysRevB.89.054420
 *
 * @note Forked on 5-November-2024 from my privately developed "mathlibs" project (https://github.com/t-weber/mathlibs).
 * @desc For further references, see the 'LITERATURE' file.
 *
 * ----------------------------------------------------------------------------
 * Magpie
 * Copyright (C) 2022-2026  Tobias WEBER (Institut Laue-Langevin (ILL),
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

#ifndef __MAGDYN_TOPO_DIRECT_H__
#define __MAGDYN_TOPO_DIRECT_H__

#include <numeric>
#include <limits>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"


namespace magdyn {
// --------------------------------------------------------------------
// direct, axis-aligned methods, see: (McClarty 2022)
// WARNING: numerically unstable and only valid along axis-aligned directions
// --------------------------------------------------------------------
/**
 * calculates the berry connections (only valid along axis-aligned directions)
 * @see equ. 7 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real, class t_mat, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::tuple<std::vector<t_vec>, t_S> berry_connections(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q, t_real delta = std::sqrt(std::numeric_limits<t_real>::epsilon()),
	bool commutator = true, const t_mat* evecs_ref = nullptr)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	constexpr const t_cplx imag{0, 1};

	// get the eigenvector phases to the same as the reference eigenvectors' phases
	// see (McClarty 2022)
	auto align_phases = [evecs_ref, &imag](t_mat& evecs)
	{
		if(!evecs_ref)
			return;
		if(evecs_ref->size2() != evecs.size2())
			return;

		// iterate bands
		for(t_size col = 0; col < evecs.size2(); ++col)
		{
			t_vec evec_ref = tl2::col<t_mat, t_vec>(*evecs_ref, col);
			t_vec evec = tl2::col<t_mat, t_vec>(evecs, col);

			t_cplx ph = std::exp(-imag * std::arg(tl2::inner(evec_ref, evec)));

			for(t_size row = 0; row < evecs.size1(); ++row)
				evecs(row, col) *= ph;
		}
	};

	auto [ evecs, S ] = get_evecs(Q, commutator);
	align_phases(evecs);

	const t_size BANDS = evecs.size2();
	const t_size DIM = Q.size();

	std::vector<t_vec> connections{};
	connections.reserve(BANDS);

	for(t_size band = 0; band < BANDS; ++band)
		connections.emplace_back(tl2::create<t_vec>(DIM));

	for(t_size dim = 0; dim < DIM; ++dim)
	{
		t_vec_real Q1 = Q;
		Q1[dim] += delta;

		t_mat evecs_Q1 = std::get<0>(get_evecs(Q1, commutator));
		align_phases(evecs_Q1);

		// differentiate eigenvector matrix
		t_mat evecs_diff = -(evecs - evecs_Q1) / delta;

		t_mat evecs_H = tl2::herm(evecs);
		t_mat C;
		if(commutator)
			C = mult_comm<t_mat>(evecs_H) * mult_comm<t_mat>(evecs_diff);
		else
			C = evecs_H * evecs_diff;

		for(t_size band = 0; band < BANDS; ++band)
			connections[band][dim] = C(band, band) * imag;
	}

	return std::make_tuple(connections, S);
}



/**
 * calculates the berry curvatures directly
 * (numerically not very stable and only valid along axis-aligned directions)
 * @see equ. 8 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::tuple<t_vec, t_S, t_vec> berry_curvatures(
	const std::function<std::tuple<t_mat, t_S>(
	const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q, const t_vec_real& Q_step1, const t_vec_real& Q_step2,
	t_real delta_diff = 1e-6, t_real delta_int = 1e-2,
	t_size dim1 = 0, t_size dim2 = 1, bool commutator = true,
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	const t_mat33_real *xtalB = nullptr)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// only valid in three dimensions
	assert(Q.size() == 3);

	const auto [ evecs, S ] = get_evecs(Q, commutator);
	const t_size BANDS = evecs.size2();

	t_vec curvatures = tl2::zero<t_vec>(BANDS);
	t_vec berry_flux = tl2::zero<t_vec>(BANDS);

	t_vec_real _Q_step1 = Q_step1;
	t_real lenQstep1 = tl2::norm<t_vec_real>(Q_step1);
	if(lenQstep1 > eps)
	{
		_Q_step1 /= lenQstep1;
		_Q_step1 *= delta_diff;
	}

	t_vec_real _Q_step2 = Q_step2;
	t_real lenQstep2 = tl2::norm<t_vec_real>(Q_step2);
	if(lenQstep2 > eps)
	{
		_Q_step2 /= lenQstep2;
		_Q_step2 *= delta_diff;
	}

	t_real Q_area = xtalB
		? tl2::norm(tl2::cross(*xtalB * Q_step1, *xtalB * Q_step2))
		: tl2::norm(tl2::cross(Q_step1, Q_step2));
	if(tl2::equals_0(Q_area, eps*eps))
		return std::make_tuple(t_vec{}, S, berry_flux);

	std::vector<t_vec> connections =
		std::get<0>(berry_connections<t_vec, t_vec_real, t_mat, t_S, t_cplx, t_real, t_size>(
			get_evecs, Q, delta_diff, commutator, &evecs));
	std::vector<t_vec> connections_h =
		std::get<0>(berry_connections<t_vec, t_vec_real, t_mat, t_S, t_cplx, t_real, t_size>(
			get_evecs, Q + _Q_step1, delta_diff, commutator, &evecs));
	std::vector<t_vec> connections_k =
		std::get<0>(berry_connections<t_vec, t_vec_real, t_mat, t_S, t_cplx, t_real, t_size>(
			get_evecs, Q + _Q_step2, delta_diff, commutator, &evecs));

	for(t_size band = 0; band < BANDS; ++band)
	{
		// differentiate connection's y component with respect to h
		t_cplx curv1 = (connections_h[band][dim2] - connections[band][dim2]) / delta_diff;
		// differentiate connection's x component with respect to k
		t_cplx curv2 = (connections_k[band][dim1] - connections[band][dim1]) / delta_diff;
		t_cplx curv = (curv1 - curv2);

		berry_flux[band] = curv * delta_int * delta_int;
		curvatures[band] = curv / Q_area;
	}

	berry_flux /= t_real(2) * tl2::pi<t_real>;
	return std::make_tuple(curvatures, S, berry_flux);
}



/**
 * calculates the chern numbers times the number of brillouin zones directly (numerically not very stable)
 * (or the berry flux in case the region is not a full brillouin zone)
 * @see equ. 9 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
t_vec chern_numbers(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	t_real delta_diff = 1e-6, t_real delta_int = 1e-2,
	t_size dim1 = 0, t_size dim2 = 1, bool commutator = true)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// grid size
	const t_size N = t_size(1. / delta_int);

	t_vec_real Q_step1 = Q_dir1 / t_real(N /*- 1*/);
	t_vec_real Q_step2 = Q_dir2 / t_real(N /*- 1*/);

	t_vec chern_nums{};

	for(t_size i = 0; i < N; ++i)
	for(t_size j = 0; j < N; ++j)
	{
		t_vec_real Q = Q_start + Q_step1*t_real(i) + Q_step2*t_real(j);

		t_vec curvs = std::get<0>(berry_curvatures<
			t_vec, t_vec_real, t_mat, t_mat33_real, t_S, t_cplx, t_real, t_size>(
				get_evecs, Q, Q_step1, Q_step2,
				delta_diff, delta_int, dim1, dim2,
				commutator, eps));

		// initialise by resetting chern numbers to zeros
		if(!chern_nums.size())
			chern_nums = tl2::zero<t_vec>(curvs.size());

		// numerically integrate the brillouin zone area for each band
		for(t_size band = 0; band < curvs.size(); ++band)
			chern_nums[band] += curvs[band] * std::pow(delta_int, t_real(4));
	}

	t_size num_bz = std::max(tl2::count_bz<t_vec_real>(Q_dir1, Q_dir2, eps), t_size(1));
	chern_nums /= t_real(2) * tl2::pi<t_real> * t_real(num_bz);

	// should be integers
	return chern_nums;
}
// --------------------------------------------------------------------
}  // namespace magdyn


#endif
