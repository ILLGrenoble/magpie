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

#ifndef __MAGDYN_TOPO_HELPERS_H__
#define __MAGDYN_TOPO_HELPERS_H__

#include <numeric>
#include <limits>
#include <cmath>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"
#include "tlibs2/libs/maths.h"



namespace magdyn {

// --------------------------------------------------------------------
// helper functions
// --------------------------------------------------------------------
template<class t_cplx, class t_real = typename t_cplx::value_type>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_complex<t_cplx>
#endif
constexpr const t_cplx g_invalid = t_cplx{ std::numeric_limits<t_real>::quiet_NaN(), std::numeric_limits<t_real>::quiet_NaN() };



/**
 * get degenerate magnon band groups
 */
template<class t_mat, class t_S, class t_real = double, class t_size = std::size_t>
std::vector<t_size> band_groups(const t_mat& berry_dot,
	const t_S& S, t_real eps = std::numeric_limits<t_real>::epsilon())
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat>
#endif
{
	t_size BANDS = berry_dot.size1();
	std::vector<t_size> groups(BANDS, 0);

	for(t_size band = 0; band < BANDS; ++band)
	{
		groups[band] = band;

		for(t_size band2 = 0; band2 < band; ++band2)
		{
			if(std::signbit(std::real(berry_dot(band, band))) != std::signbit(std::real(berry_dot(band2, band2))))
				continue;
			if(!tl2::equals_0<t_real>(S.E_and_S[band].E - S.E_and_S[band2].E, eps))
				continue;

			groups[band] = groups[band2];
			break;
		}
	}

	return groups;
};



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
			t_vec_real Q_ord = Q + t_real(*ord_sign)*magdyn->GetOrderingWavevector();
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
}  // namespace magdyn


#endif
