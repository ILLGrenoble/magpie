/**
 * magnetic dynamics -- differential topological calculations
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
 *  - (Bhowmick 2020) D. Bhowmick and P. Sengupta, Phys. Rev. B 101, 214403 (2020)
 *                    https://doi.org/10.1103/PhysRevB.101.214403
 *                    https://arxiv.org/abs/2001.07008
 *  - (Kubo 1957) R. Kubo, J. Phys. Soc. Jpn. 12, pp. 570-586 (1957)
 *                https://doi.org/10.1143/JPSJ.12.570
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

#ifndef __MAGDYN_TOPO_DIFF_H__
#define __MAGDYN_TOPO_DIFF_H__

#include <numeric>
#include <limits>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"


namespace magdyn {
// --------------------------------------------------------------------
// differentiation-based methods, see: (Kubo 1957), (Bhowmick 2020) Appendix C
// --------------------------------------------------------------------

/**
 * calculates the berry curvatures via the differentiation method
 * @see equs. C2 and C3 in (Bhowmick 2020)
 * @see (Kubo 1957)
 * @see (Colpa 1978)
 * @see equ. 8 in (McClarty 2022)
 * @see https://en.wikipedia.org/wiki/Berry_connection_and_curvature
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::tuple<t_vec, t_S, t_vec> berry_curvatures_diff(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const std::function<t_mat(const t_vec_real& Q, const t_vec_real& dQ)>& get_dH,
	const t_vec_real& Q, const t_vec_real& Q_step1, const t_vec_real& Q_step2,
	bool commutator = true, t_real eps = std::numeric_limits<t_real>::epsilon(),
	const t_mat33_real *xtalB = nullptr, std::vector<t_size> *_groups = nullptr)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// only valid in three dimensions
	assert(Q.size() == 3);

	const auto [ evecs, S ] = get_evecs(Q, commutator);
	const t_size BANDS = evecs.size2();

	if(BANDS == 0 || S.E_and_S.size() != BANDS)
		return std::make_tuple(t_vec{}, S, t_vec{});

	t_mat dH1 = tl2::herm(evecs) * get_dH(Q, Q_step1) * evecs;
	t_mat dH2 = tl2::herm(evecs) * get_dH(Q, Q_step2) * evecs;

	t_vec berry_flux = tl2::zero<t_vec>(BANDS);
	t_mat dot = berry_dot<t_mat>(evecs, evecs, true);
	std::vector<t_size> groups = band_groups(dot, S, eps);

	for(t_size band = 0; band < BANDS; ++band)
	for(t_size band2 = 0; band2 < BANDS; ++band2)
	{
		if(groups[band] == groups[band2])
			continue;

		t_real dh = t_real(2) * std::imag(dH1(band, band2) * dH2(band2, band));
		if(std::signbit(std::real(dot(band, band))) == std::signbit(std::real(dot(band2, band2))))
			dh = -dh;

		if(tl2::equals_0(S.E_and_S[band].E - S.E_and_S[band2].E, eps))
		{
			if(!tl2::equals_0(std::abs(dh), eps*eps))
				berry_flux[groups[band]] = g_invalid<t_cplx>;
			continue;
		}

		berry_flux[groups[band]] += dh / std::pow(S.E_and_S[band].E - S.E_and_S[band2].E, t_real(2));
	}  // band

	for(t_size band = 0; band < BANDS; ++band)
		berry_flux[band] = berry_flux[groups[band]];

	if(_groups)
		*_groups = std::move(groups);

	t_real Q_area = xtalB
		? tl2::norm(tl2::cross(*xtalB * Q_step1, *xtalB * Q_step2))
		: tl2::norm(tl2::cross(Q_step1, Q_step2));
	if(tl2::equals_0(Q_area, eps*eps))
		return std::make_tuple(tl2::create_init<t_vec>(BANDS, g_invalid<t_cplx>), S, berry_flux / (t_real(2) * tl2::pi<t_real>));

	return std::make_tuple(berry_flux / Q_area, S, berry_flux / (t_real(2) * tl2::pi<t_real>));
}


// --------------------------------------------------------------------
}  // namespace magdyn


#endif
