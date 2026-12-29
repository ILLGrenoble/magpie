/**
 * magnetic dynamics -- topological calculations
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

#ifndef __MAGDYN_TOPO_H__
#define __MAGDYN_TOPO_H__

#include <boost/asio.hpp>

#include <numeric>
#include <limits>
#include <thread>
#include <mutex>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"
#include "magdyn.h"



namespace magdyn {

// --------------------------------------------------------------------
// helper functions
// --------------------------------------------------------------------
template<class t_cplx, class t_real = typename t_cplx::value_type> requires tl2::is_complex<t_cplx>
constexpr const t_cplx g_invalid = t_cplx{ std::numeric_limits<t_real>::quiet_NaN(), std::numeric_limits<t_real>::quiet_NaN() };



/**
 * count the degeneracy of a band
 */
template<class t_S, class t_real = double, class t_size = std::size_t>
t_size count_degeneracy(const t_S& S, t_size band_beg, t_size band_end,
	t_real eps = std::numeric_limits<t_real>::epsilon())
{
	t_size num_degen_bands = 1;

	for(t_size band = band_beg + 1; band < band_end; ++band)
	{
		// don't mix magnon creation and annihilation
		if(std::signbit(S.E_and_S[band_beg].E) != std::signbit(S.E_and_S[band].E))
			break;
		// same band energy?
		if(!tl2::equals(S.E_and_S[band_beg].E, S.E_and_S[band].E, eps))
			break;

		++num_degen_bands;
	}

	return num_degen_bands;
};



/**
 * count the degeneracies of the bands
 */
template<class t_size = std::size_t>
std::vector<t_size> get_degen_sizes(const std::vector<bool>& degen_pairs)
{
	std::vector<t_size> sizes(degen_pairs.size(), 0);
	for(t_size band = 0; band < degen_pairs.size();)
	{
		t_size num_degen = 1;
		while(band + num_degen < degen_pairs.size() && degen_pairs[band + num_degen - 1])
			++num_degen;

		sizes[band] = num_degen;
		band += num_degen;
	}

	return sizes;
};



/**
 * band eigenstate matrix  product
 * @see equ. 2 in (Nakamura 2024)
 * @see (Fukui 2005)
 * @see (Naidu 2011)
 */
template<class t_mat>
t_mat berry_dot(const t_mat& mat1, const t_mat& mat2, bool commutator = true)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat>
#endif
{
	t_mat S = commutator
	  ? tl2::herm(mat1) * mult_comm<t_mat>(mat2)
		: tl2::herm(mat1) * mat2;

	return S;
}



/**
 * band eigenvector inner product with grouped magnon bands
 * @see equ. 2 in (Nakamura 2024)
 * @see (Fukui 2005)
 * @see (Naidu 2011)
 */
template<class t_size, class t_vec, class t_mat,
	class t_cplx = typename t_mat::value_type, class t_real = typename t_cplx::value_type>
std::pair<t_cplx, bool> berry_dot(
  const t_mat& vecs1, const t_mat& vecs2, bool commutator = true,
  t_real eps = std::numeric_limits<t_real>::epsilon(),
	t_size group_beg = 0, t_size group_len = 1)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec>
#endif
{
	t_mat mat1 = tl2::submat(vecs1, 0, group_beg, vecs1.size1(), group_len);
	t_mat mat2 = tl2::submat(vecs2, 0, group_beg, vecs2.size1(), group_len);
	t_mat S = berry_dot<t_mat>(mat1, mat2, commutator);

	bool valid = true;
	t_cplx val = tl2::det<t_mat>(S);
	t_real len = std::abs(val);
	if(len > eps && !std::isnan(len) && !std::isinf(len))
		val /= len;
	else
		valid = false;

	return std::make_pair(val, valid);
}



/**
 * berry dot over a loop
 * @see equs. 3a & 3b in (Nakamura 2024)
 * @see (Fukui 2005)
 */
template<class t_size, class t_vec, class t_mat,
	class t_cplx = typename t_mat::value_type, class t_real = typename t_cplx::value_type>
std::pair<t_cplx, bool> berry_loop(
	const std::array<const t_mat*, 4>& loop /* 00, 01, 10, 11*/,
	bool commutator = true, t_real eps = std::numeric_limits<t_real>::epsilon(),
	t_size group_beg = 0, t_size group_len = 1)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec>
#endif
{
	auto [ dot0, dot0_ok ] = berry_dot<t_size, t_vec>(*loop[0], *loop[2], commutator, eps, group_beg, group_len);
	auto [ dot1, dot1_ok ] = berry_dot<t_size, t_vec>(*loop[2], *loop[3], commutator, eps, group_beg, group_len);
	auto [ dot2, dot2_ok ] = berry_dot<t_size, t_vec>(*loop[3], *loop[1], commutator, eps, group_beg, group_len);
	auto [ dot3, dot3_ok ] = berry_dot<t_size, t_vec>(*loop[1], *loop[0], commutator, eps, group_beg, group_len);

	return std::make_pair(-std::arg(dot0 * dot1 * dot2 * dot3), dot0_ok && dot1_ok && dot2_ok && dot3_ok);
}



/**
 * get a function returning the matrix of eigenstates at specific Q
 */
template<class t_mat, class t_vec, class t_vec_real, class t_magdyn, class t_perm>
std::function<std::tuple<t_mat, typename t_magdyn::SofQE>(const t_vec_real& Q, bool)>
get_evecmat_func(const t_magdyn *magdyn, const t_perm *perm = nullptr,
  bool use_site_phases = false, std::optional<int> ord_sign = std::nullopt)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	using t_cplx = typename t_magdyn::t_cplx_;
	using t_real = typename t_magdyn::t_real_;
	using MagneticSite = typename t_magdyn::MagneticSite;

	constexpr const t_cplx imag(0., 1.);
	constexpr const t_real twopi = t_real(2) * tl2::pi<t_real>;

	return [magdyn, perm, imag, twopi, use_site_phases, ord_sign](const t_vec_real& Q, bool commutator)
		-> std::tuple<t_mat, typename t_magdyn::SofQE>
	{
		typename t_magdyn::SofQE S;
		if(ord_sign)
		{
			t_vec_real Q_ord = Q + magdyn->GetOrderingWavevector() * t_real(*ord_sign);
			S = magdyn->CalcEnergiesFromHamiltonian(magdyn->CalcHamiltonian(Q_ord), Q_ord, false, &Q);
		}
		else
		{
			S = magdyn->CalcEnergies(Q, false);
		}

		const std::size_t N = magdyn->GetMagneticSitesCount();
		const std::size_t num_ord = (magdyn->IsIncommensurate() && !ord_sign) ? 3 : 1;

		t_vec site_phases = tl2::create_init<t_vec>(N, t_real(1));
		if(use_site_phases)
		{
			const t_real phase_sign = magdyn->GetPhaseSign();

			for(std::size_t site_idx = 0; site_idx < N; ++site_idx)
			{
				const MagneticSite& s = magdyn->GetMagneticSite(site_idx);
				site_phases[site_idx] = std::exp(-phase_sign * imag * twopi *
					tl2::inner<t_vec_real>(s.pos_calc, Q));
			}
		}

		t_mat M = tl2::zero<t_mat>(2*N * num_ord, S.E_and_S.size());
		for(std::size_t E_idx = 0; E_idx < S.E_and_S.size(); ++E_idx)
		{
			const t_vec& state = commutator ? S.E_and_S[E_idx].state_comm : S.E_and_S[E_idx].state;
			if(state.size() != 2*N)
				continue;

			std::size_t ord_idx = 0;
			if(num_ord > 1)
				ord_idx = S.E_and_S[E_idx].ordering_sign < 0 ? 2 : (S.E_and_S[E_idx].ordering_sign > 0 ? 1 : 0);
			for(std::size_t site_idx = 0; site_idx < N; ++site_idx)
			{
				M(            ord_idx*N + site_idx, E_idx) = state[site_idx] * site_phases[site_idx];
				M(num_ord*N + ord_idx*N + site_idx, E_idx) = state[N + site_idx] * site_phases[site_idx];
			}
		}

		if(perm)
		{
			M = tl2::reorder_cols<t_mat, t_vec>(M, *perm);
			S.E_and_S = tl2::reorder(S.E_and_S, *perm);
		}

		return std::make_tuple(M, S);
	};
}
// --------------------------------------------------------------------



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
	typename t_cplx = typename t_vec::value_type,
	typename t_real = typename t_cplx::value_type,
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
template<class t_vec, class t_vec_real,
	class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type,
	typename t_real = typename t_cplx::value_type,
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
	t_size BANDS = evecs.size2();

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
template<class t_vec, class t_vec_real,
	class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type,
	typename t_real = typename t_cplx::value_type,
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



// --------------------------------------------------------------------
// FHS methods, see: (Fukui 2005) and (Nakamura 2024)
// --------------------------------------------------------------------
/**
 * calculates the berry curvatures via the FHS method
 * @see (Nakamura 2024)
 * @see (Fukui 2005)
 * @see equ. 8 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real,
	class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type,
	typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::tuple<t_vec, t_S, t_vec> berry_curvatures_fhs(
	const std::function<std::tuple<t_mat, t_S>(
	const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q, const t_vec_real& Q_step1, const t_vec_real& Q_step2,
	bool centre_Q = true, bool commutator = true,
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	const t_mat33_real *xtalB = nullptr, std::vector<t_size> *groups = nullptr)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// only valid in three dimensions
	assert(Q.size() == 3);

	const auto [ evecs, S ] = get_evecs(Q, commutator);
	t_size BANDS = evecs.size2();

	t_vec curvatures = tl2::zero<t_vec>(BANDS);
	t_vec berry_flux = tl2::zero<t_vec>(BANDS);

	if(BANDS == 0)
		return std::make_tuple(curvatures, S, t_vec{});

	t_real Q_area = xtalB
		? tl2::norm(tl2::cross(*xtalB * Q_step1, *xtalB * Q_step2))
		: tl2::norm(tl2::cross(Q_step1, Q_step2));
	if(tl2::equals_0(Q_area, eps*eps))
		return std::make_tuple(tl2::create_init<t_vec>(BANDS, g_invalid<t_cplx>), S, berry_flux);

	t_vec_real Q00 = Q;
	if(centre_Q)
		Q00 -= Q_step1*t_real(0.5) + Q_step2*t_real(0.5);
	t_vec_real Q01 = Q00 + Q_step2;
	t_vec_real Q10 = Q00 + Q_step1;
	t_vec_real Q11 = Q00 + Q_step1 + Q_step2;

	auto [ evecs00, S00 ] = centre_Q ? get_evecs(Q00, commutator) : std::make_tuple(evecs, S);
	auto [ evecs01, S01 ] = get_evecs(Q01, commutator);
	auto [ evecs10, S10 ] = get_evecs(Q10, commutator);
	auto [ evecs11, S11 ] = get_evecs(Q11, commutator);

	if(evecs00.size2() != BANDS || evecs01.size2() != BANDS || evecs10.size2() != BANDS || evecs11.size2() != BANDS)
		return std::make_tuple(tl2::create_init<t_vec>(BANDS, g_invalid<t_cplx>), S, t_vec{});

	std::array<const t_mat*, 4> loop { &evecs00, &evecs01, &evecs10, &evecs11 };

	// determine maximum band degeneracies
	// TODO: determine for entire band, not for each grid point separately
	std::vector<bool> degen_pairs(BANDS, false);
	for(const t_S* cur_S : std::array<const t_S*, 5>{ &S, &S00, &S01, &S10, &S11 })
	{
		if(cur_S->E_and_S.size() != BANDS)
			continue;

		for(t_size band = 0; band < BANDS - 1; ++band)
			degen_pairs[band] = degen_pairs[band] || (count_degeneracy(*cur_S, band, band + 2, eps) > 1);
	}

	std::vector<t_size> degen_bands = get_degen_sizes<t_size>(degen_pairs);

	// determine band crossings
	std::vector<bool> crossing(BANDS, false);
	for(t_size band = 0; band < BANDS; band += degen_bands[band])
	{
		// no crossing if berry loop is valid
		if(berry_loop<t_size, t_vec>(loop, commutator, eps, band, degen_bands[band]).second)
			continue;

		for(t_size band2 = band; band2 < band + degen_bands[band]; ++band2)
			crossing[band2] = true;
	}

	// found crossings
	if(std::find(crossing.begin(), crossing.end(), true) != crossing.end())
	{
		for(const t_mat *loop_elem : loop)
		{
			t_mat vecs_new = *loop_elem;
			std::vector<bool> used(BANDS, false);

			t_mat dot = berry_dot<t_mat>(evecs, *loop_elem, commutator);
			bool ok = true;
			for(t_size band = 0; band < BANDS; ++band)
			{
				if(!crossing[band])
					continue;

				t_real max_dot = -std::numeric_limits<t_real>::max();
				t_size max_band = BANDS;
				for(t_size band2 = 0; band2 < BANDS; ++band2)
				{
					if(!crossing[band2] || used[band2])
						continue;

					t_real cur_dot = std::abs(dot(band, band2));
					if(cur_dot <= max_dot)
						continue;

					max_dot = cur_dot;
					max_band = band2;
				}

				if(max_band >= BANDS)
				{
					ok = false;
					break;
				}

				used[max_band] = true;
				tl2::set_col<t_mat, t_vec>(vecs_new, tl2::col<t_mat, t_vec>(*loop_elem, max_band), band);
			}

			if(ok)
				*const_cast<t_mat*>(loop_elem) = vecs_new;
		}  // loop
	}

	if(groups)
		*groups = std::vector<t_size>(BANDS, 0);

	// see equs. 3a & 3b in (Nakamura 2024)
	for(t_size band = 0; band < BANDS; band += degen_bands[band])
	{
		auto [ angle, valid ] = berry_loop<t_size, t_vec>(loop, commutator, eps, band, degen_bands[band]);
		t_cplx curv = valid ? angle : g_invalid<t_cplx>;

		for(t_size band2 = band; band2 < band + degen_bands[band]; ++band2)
		{
			berry_flux[band2] = curv /*/ t_real(num_degen_bands)*/;
			curvatures[band2] = (curv / Q_area /*/ t_real(num_degen_bands)*/);
			if(groups)
				(*groups)[band2] = band;
		}
	}

	berry_flux /= t_real(2) * tl2::pi<t_real>;
	return std::make_tuple(curvatures, S, berry_flux);
}



/**
 * calculates the chern numbers times the number of brillouin zones via the fhs method
 * (the region has to be a full brillouin zone)
 * @see (Nakamura 2024)
 * @see (Fukui 2005)
 * @see equ. 9 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real, class t_mat, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
t_vec chern_numbers_fhs(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_size Q_grid_x = 64, t_size Q_grid_y = 64,
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	bool commutator = true, std::vector<t_size> *groups = nullptr,
	t_size num_bands = 0, t_size num_threads = 0 /* automatic */)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// create grid
	t_vec_real Q_step1 = Q_dir1 / t_real(Q_grid_x);
	t_vec_real Q_step2 = Q_dir2 / t_real(Q_grid_y);
	std::vector<t_mat> grid((Q_grid_x + 1) * (Q_grid_y + 1));
	std::vector<t_S> grid_S((Q_grid_x + 1) * (Q_grid_y + 1));

	// determine number of threads
	if(num_threads == 0)
		num_threads = std::max<t_size>(1, std::thread::hardware_concurrency() / 2);

	// thread pool and tasks
	using t_pool = boost::asio::thread_pool;
	using t_task = std::packaged_task<bool()>;
	using t_taskptr = std::shared_ptr<t_task>;

	t_pool pool{num_threads};
	std::vector<t_taskptr> tasks;
	tasks.reserve(grid.size());

	std::vector<bool> degen_pairs(num_bands, false);  // max. band degeneracies
	std::mutex mtx;

	for(t_size i = 0; i < Q_grid_x + 1; ++i)
	for(t_size j = 0; j < Q_grid_y + 1; ++j)
	{
		auto task = [i, j, Q_grid_y, num_bands, eps, &grid, &grid_S, &degen_pairs,
			&get_evecs, &Q_start, &Q_step1, &Q_step2, commutator, &mtx]() -> bool
		{
			t_vec_real Q = Q_start + Q_step1*t_real(i) + Q_step2*t_real(j);
			auto [ evecs, S ] = get_evecs(Q, commutator);
			if(evecs.size2() != num_bands || S.E_and_S.size() != num_bands)
				return false;

			// determine max. band degeneracies
			std::lock_guard<std::mutex> _lck{mtx};
			for(t_size band = 0; band + 1 < num_bands; ++band)
			{
				t_size degen_count = count_degeneracy(S, band, band + 2, eps);
				degen_pairs[band] = degen_pairs[band] || degen_count > 1;
			}

			grid[i*(Q_grid_y + 1) + j] = std::move(evecs);
			grid_S[i*(Q_grid_y + 1) + j] = std::move(S);
			return true;
		};  // task

		t_taskptr taskptr = std::make_shared<t_task>(task);
		tasks.push_back(taskptr);
		boost::asio::post(pool, [taskptr]() { (*taskptr)(); });
	}  // grid

	pool.join();
	if(num_bands == 0)
		return t_vec{};

	std::vector<t_size> degen_bands = get_degen_sizes<t_size>(degen_pairs);

	t_vec chern_nums{};
	if(!chern_nums.size())
		chern_nums = tl2::zero<t_vec>(num_bands);
	if(groups)
		*groups = std::vector<t_size>(num_bands, 0);

	// see equs. 3a & 3b in (Nakamura 2024)
	for(t_size i0 = 0; i0 < Q_grid_x; ++i0)
	for(t_size j0 = 0; j0 < Q_grid_y; ++j0)
	{
		std::array<const t_mat*, 4> loop{
			&grid[i0*(Q_grid_y + 1) + j0],
			&grid[i0*(Q_grid_y + 1) + j0 + 1],
			&grid[(i0 + 1)*(Q_grid_y + 1) + j0],
			&grid[(i0 + 1)*(Q_grid_y + 1) + j0 + 1]
		};

		// bands fully separated?
		bool full_sep = true;
		for(t_size band = 0; band < num_bands && full_sep; band += degen_bands[band])
		{
			auto [ angle, valid ] = berry_loop<t_size, t_vec>(loop, commutator, eps, band, degen_bands[band]);
			full_sep = valid && !tl2::equals<t_real>(std::abs(angle), tl2::pi<t_real>, eps);
		}
		if(full_sep)
			continue;

		// gaps
		for(t_size half : { t_size(0), num_bands / 2 })
		for(t_size len = 1; len < num_bands / 2; ++len)
		{
			if(degen_pairs[half + len - 1])
				continue;
			auto [ angle, valid ] = berry_loop<t_size, t_vec>(loop, commutator, eps, half, len);
			degen_pairs[half + len - 1] = !valid || tl2::equals<t_real>(std::abs(angle), tl2::pi<t_real>, eps);
		}
	}

	degen_bands = get_degen_sizes<t_size>(degen_pairs);
	if(groups)
	{
		for(t_size band = 0; band < num_bands; band += degen_bands[band])
			for(t_size band2 = band; band2 < band + degen_bands[band]; ++band2)
				(*groups)[band2] = band;
	}

	// see equs. 3a & 3b in (Nakamura 2024)
	for(t_size i0 = 0; i0 < Q_grid_x; ++i0)
	for(t_size j0 = 0; j0 < Q_grid_y; ++j0)
	{
		std::array<const t_mat*, 4> loop{
			&grid[i0*(Q_grid_y + 1) + j0],
			&grid[i0*(Q_grid_y + 1) + j0 + 1],
			&grid[(i0 + 1)*(Q_grid_y + 1) + j0],
			&grid[(i0 + 1)*(Q_grid_y + 1) + j0 + 1]
		};

		// calculate chern numbers per group of magnon bands
		for(t_size band = 0; band < num_bands; band += degen_bands[band])
		{
			auto [ angle, valid ] = berry_loop<t_size, t_vec>(loop, commutator, eps, band, degen_bands[band]);
			t_cplx delta_chern = valid ? angle : g_invalid<t_cplx>;

			for(t_size band2 = band; band2 < band + degen_bands[band]; ++band2)
				chern_nums[band2] += delta_chern;
		}
	}  // grid

	t_size num_bz = std::max(tl2::count_bz<t_vec_real>(Q_dir1, Q_dir2, eps), t_size(1));
	for(t_size band = 0; band < num_bands; ++band)
		chern_nums[band] /= t_real(2) * tl2::pi<t_real> * t_real(num_bz);

	// should be integers
	return chern_nums;
}



/**
 * thermal hall conductivity
 * @see equs. 22 & 23 in (Matsumoto 2011)
 * @see (Matsumoto 2014)
 * @see https://en.wikipedia.org/wiki/Thermal_Hall_effect
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::vector<t_real> thermal_hall_cond_fhs(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_size Q_grid_x = 64, t_size Q_grid_y = 64, const std::vector<t_real>& Ts = { 10. },
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	bool commutator = true, t_size num_threads = 0 /* automatic */)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_mat<t_mat33_real> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// grid
	bool centre_Q = true;
	t_vec_real Q_step1 = Q_dir1 / t_real(Q_grid_x);
	t_vec_real Q_step2 = Q_dir2 / t_real(Q_grid_y);

	// determine number of threads
	if(num_threads == 0)
		num_threads = std::max<t_size>(1, std::thread::hardware_concurrency() / 2);

	// thread pool and tasks
	using t_pool = boost::asio::thread_pool;
	using t_task = std::packaged_task<t_vec()>;
	using t_taskptr = std::shared_ptr<t_task>;

	t_pool pool{num_threads};
	std::vector<t_taskptr> tasks;
	tasks.reserve(Q_grid_x);

	for(t_size i = 0; i < Q_grid_x; ++i)
	{
		auto task = [i, &Ts, &Q_start, &Q_step1, &Q_step2, centre_Q, Q_grid_y, &get_evecs, eps, commutator]() -> t_vec
		{
			t_vec cond_part = tl2::zero<t_vec>(Ts.size());

			for(t_size j = 0; j < Q_grid_y; ++j)
			{
				t_vec_real Q = Q_start + Q_step1*t_real(i) + Q_step2*t_real(j);
				if(centre_Q)
					Q += Q_step1*t_real(0.5) + Q_step2*t_real(0.5);

				std::vector<t_size> groups;
				auto [ curvs, S, flux ] = berry_curvatures_fhs<
					t_vec, t_vec_real, t_mat, t_mat33_real, t_S, t_cplx, t_real, t_size>(
						get_evecs, Q, Q_step1, Q_step2, true, commutator, eps, nullptr /*xtalB*/, &groups);

				t_size num_bands = S.E_and_S.size();
				if(num_bands == 0 || flux.size() != num_bands || groups.size() != num_bands)
					return tl2::create_init<t_vec>(Ts.size(), g_invalid<t_cplx>);

				for(t_size band = 0; band < num_bands / 2; )  // ignore -E
				{
					t_size band_end = band + 1;
					for(; band_end < num_bands / 2 && groups[band_end] == groups[band]; ++band_end);

					for(t_size temp = 0; temp < Ts.size(); ++temp)
					{
						t_real w = t_real(0);
						for(t_size band2 = band; band2 < band_end; ++band2)
						{
							if(S.E_and_S[band2].E <= t_real(0))
								continue;

							t_real bose_p = tl2::bose<t_real>(S.E_and_S[band2].E, Ts[temp], false, false);
							t_real bose_m = tl2::bose<t_real>(-S.E_and_S[band2].E, Ts[temp], false, false);

							constexpr const t_size iters = 256;
							w += bose_p * std::pow(S.E_and_S[band2].E / (Ts[temp] * tl2::kB<t_real> * tl2::kelvin<t_real>/tl2::meV<t_real>), t_real(2))
								- t_real(2)*tl2::polylog<t_real>(-t_real(1)/bose_m, 2, true, iters, eps);
						}  // band2

						cond_part[temp] -= w/t_real(band_end - band) * flux[band];
					}  // T

					band = band_end;
				}  // band
			}  // Q_grid_y

			return cond_part;
		};  // task

		t_taskptr taskptr = std::make_shared<t_task>(task);
		tasks.push_back(taskptr);
		boost::asio::post(pool, [taskptr]() { (*taskptr)(); });
	}  // Q_grid_x

	std::vector<t_real> cond(Ts.size(), t_real(0));
	for(t_taskptr& task : tasks)
	{
		t_vec cond_part = task->get_future().get();
		for(t_size temp = 0; temp < Ts.size(); ++temp)
			cond[temp] += std::real(cond_part[temp]);
	}

	t_size num_bz = std::max(tl2::count_bz<t_vec_real>(Q_dir1, Q_dir2, eps), t_size(1));
	for(t_size idx = 0; idx < cond.size(); ++idx)
	{
		cond[idx] *= Ts[idx] / t_real(num_bz);
		cond[idx] *= t_real(tl2::kB<t_real>/tl2::h<t_real>*tl2::kB<t_real>
			* tl2::kelvin<t_real>*tl2::kelvin<t_real> / tl2::watt<t_real>);
	}

	return cond;
}
// --------------------------------------------------------------------
}  // namespace magdyn



// --------------------------------------------------------------------
// magpie interface
// --------------------------------------------------------------------
/**
 * get the berry connection for each magnon band
 */
MAGDYN_TEMPL
std::tuple<std::vector<t_vec>, MAGDYN_TYPE::SofQE>
MAGDYN_INST::CalcBerryConnections(const t_vec3_real& Q, t_real delta,
	const std::vector<t_size>* perm) const
{
	constexpr const bool commutator = true;
	constexpr const bool use_site_phases = true;

	//SetUniteDegenerateEnergies(false);
	if(m_unite_degenerate_energies)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Merging of degeneracies has to be disabled for topological calculations."
			<< std::endl;
		return std::make_tuple(std::vector<t_vec>{}, MAGDYN_TYPE::SofQE{});
	}

	auto evec_func = get_evecmat_func<t_mat, t_vec, t_vec3_real>(this, perm, use_site_phases);

	return berry_connections<t_vec, t_vec3_real, t_mat, SofQE, t_cplx, t_real, t_size>(
		evec_func, Q, delta, commutator);
}



/**
 * get the berry curvature for each magnon band
 */
MAGDYN_TEMPL
std::tuple<t_vec, MAGDYN_TYPE::SofQE, t_vec>
MAGDYN_INST::CalcBerryCurvatures(
	const t_vec3_real& Q, const t_vec3_real& Q_step1, const t_vec3_real& Q_step2,
	const std::vector<t_size>* perm) const
{
	constexpr const int calc_method = 1;
	constexpr const bool commutator = true;
	constexpr const bool use_site_phases = true;
	constexpr const bool centre_Q = true;

	//SetUniteDegenerateEnergies(false);
	if(m_unite_degenerate_energies)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Merging of degeneracies has to be disabled for topological calculations."
			<< std::endl;
		return std::make_tuple(t_vec{}, MAGDYN_TYPE::SofQE{}, t_vec{});
	}

	auto calc = [this, &Q, &Q_step1, &Q_step2](const auto& evec_func)
	{
		if constexpr(calc_method == 0)
		{
			const t_real delta_diff = 1e-6, delta_int = 2e-2;
			const t_size dim1 = 0, dim2 = 1;

			return berry_curvatures<
				t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
					evec_func, Q, Q_step1, Q_step2,
					delta_diff, delta_int, dim1, dim2,
					commutator, m_eps, &m_xtalB);
		}
		else
		{
			return berry_curvatures_fhs<
				t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
					evec_func, Q, Q_step1, Q_step2, centre_Q,
					commutator, m_eps, &m_xtalB);
		}
	};

	// commensurate
	if(!IsIncommensurate())
		return calc(get_evecmat_func<t_mat, t_vec, t_vec3_real>(this, perm, use_site_phases));

	// incommensurate
	SofQE S = CalcEnergies(Q, false);
	const t_size num_bands = S.E_and_S.size();

	t_vec ord_curv[3], ord_flux[3];
	t_size num_expected = 0;
	for(int ord_sign : { 0, 1, -1 })
	{
		t_size ord_idx = ord_sign < 0 ? 2 : (ord_sign > 0 ? 1 : 0);
		if(!GetCalcHamiltonian()[ord_idx])
			continue;

		std::tie(ord_curv[ord_idx], std::ignore, ord_flux[ord_idx]) =
			calc(get_evecmat_func<t_mat, t_vec, t_vec3_real>(
				this, static_cast<const std::vector<t_size>*>(nullptr), use_site_phases, ord_sign));

		// invalid
		if(ord_curv[ord_idx].size() != ord_flux[ord_idx].size())
			return std::make_tuple(t_vec{}, S, t_vec{});
		num_expected += ord_curv[ord_idx].size();
	}

	if(num_expected != num_bands)
		return std::make_tuple(t_vec{}, S, t_vec{});

	t_vec curv = tl2::zero<t_vec>(num_bands);
	t_vec flux = tl2::zero<t_vec>(num_bands);
	t_size ord_band[3] = { 0, 0, 0 };
	for(t_size band = 0; band < num_bands; ++band)
	{
		t_size ord_idx = S.E_and_S[band].ordering_sign < 0 ? 2 : (S.E_and_S[band].ordering_sign > 0 ? 1 : 0);
		if(ord_band[ord_idx] >= ord_curv[ord_idx].size())
			return std::make_tuple(t_vec{}, S, t_vec{});

		curv[band] = ord_curv[ord_idx][ord_band[ord_idx]];
		flux[band] = ord_flux[ord_idx][ord_band[ord_idx]];
		++ord_band[ord_idx];
	}

	if(perm)
	{
		curv = tl2::reorder(curv, *perm);
		S.E_and_S = tl2::reorder(S.E_and_S, *perm);
		flux = tl2::reorder(flux, *perm);
	}

	return std::make_tuple(curv, S, flux);
}



/**
 * get the chern number times the number of brillouin zones for each magnon band
 * (or the berry flux in case the region is not a full brillouin zone)
 */
MAGDYN_TEMPL
t_vec MAGDYN_INST::CalcChernNumbers(
	const t_vec3_real& Q_start, const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2,
	t_size Q_grid_x, t_size Q_grid_y, std::vector<t_size> *groups, t_size num_threads) const
{
	constexpr const int calc_method = 1;
	constexpr const bool commutator = true;
	constexpr const bool use_site_phases = (calc_method != 0);

	//SetUniteDegenerateEnergies(false);
	if(m_unite_degenerate_energies)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Merging of degeneracies has to be disabled for topological calculations."
			<< std::endl;
		return t_vec{};
	}

	if(tl2::count_bz<t_vec3_real>(Q_dir1, Q_dir2, m_eps) == 0)
	{
		MAGDYN_CERR_OPT << "Magdyn warning: "
			<< "Chern number calculation needs a full Brillouin zone."
			<< std::endl;
		return t_vec{};
	}

	std::vector<t_size> *perm = nullptr;
	auto evec_func = get_evecmat_func<t_mat, t_vec, t_vec3_real>(this, perm, use_site_phases);

	if constexpr(calc_method == 0)
	{
		const t_real delta_diff = 1e-6;
		const t_real delta_int = 1e-2;
		const t_size dim1 = 0, dim2 = 1;

		return chern_numbers<t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE,
			t_cplx, t_real, t_size>(
				evec_func, Q_start, Q_dir1, Q_dir2, m_eps,
				delta_diff, delta_int, dim1, dim2,
				commutator);
	}
	else
	{
		const t_size num_bands = GetExpectedBandsCount();

		return chern_numbers_fhs<t_vec, t_vec3_real, t_mat, SofQE,
			t_cplx, t_real, t_size>(
				evec_func, Q_start, Q_dir1, Q_dir2,
				Q_grid_x, Q_grid_y,
				m_eps, commutator, groups,
				num_bands, num_threads);
	}
}



/**
 * thermal hall conductivity
 */
MAGDYN_TEMPL
std::vector<t_real> MAGDYN_INST::CalcThermalHallConductivity(
	const t_vec3_real& Q_start, const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2,
	t_size Q_grid_x, t_size Q_grid_y, const std::vector<t_real>& Ts, t_size num_threads) const
{
	constexpr const bool commutator = true;
	constexpr const bool use_site_phases = true;

	//SetUniteDegenerateEnergies(false);
	if(m_unite_degenerate_energies)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Merging of degeneracies has to be disabled for topological calculations."
			<< std::endl;
		return std::vector<t_real>{};
	}

	if(IsIncommensurate())
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Thermal Hall calculation is not yet supported for incommensurate order."
			<< std::endl;
		return std::vector<t_real>{};
	}

	if(tl2::count_bz<t_vec3_real>(Q_dir1, Q_dir2, m_eps) == 0)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Thermal Hall conductivity calculation needs a full Brillouin zone."
			<< std::endl;
		return std::vector<t_real>{};
	}

	auto evec_func = get_evecmat_func<t_mat, t_vec, t_vec3_real>(
		this, static_cast<const std::vector<t_size>*>(nullptr), use_site_phases);

	return thermal_hall_cond_fhs<
		t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
			evec_func, Q_start, Q_dir1, Q_dir2, Q_grid_x, Q_grid_y,
			Ts, m_eps, commutator, num_threads);
}
// --------------------------------------------------------------------


#endif
