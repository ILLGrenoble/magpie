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

#ifndef __MAGDYN_TOPO_H__
#define __MAGDYN_TOPO_H__

#include <numeric>
#include <limits>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"

#include "magdyn.h"
#include "libs/topology/helpers.h"
#include "libs/topology/direct.h"
#include "libs/topology/grid.h"
#include "libs/topology/diff.h"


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
	const std::vector<t_size>* perm, int calc_method) const
{
	// select default method
	if(calc_method < 0)
		calc_method = 2;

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

	auto calc = [this, &Q, &Q_step1, &Q_step2, calc_method](const auto& evec_func, int ord_sign = 0)
	{
		if(calc_method == 0)
		{
			const t_real delta_diff = 1e-6, delta_int = 2e-2;
			const t_size dim1 = 0, dim2 = 1;

			return berry_curvatures<
				t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
					evec_func, Q, Q_step1, Q_step2,
					delta_diff, delta_int, dim1, dim2,
					commutator, m_eps, &m_xtalB);
		}
		else if(calc_method == 1)
		{
			return berry_curvatures_grid<
				t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
					evec_func, Q, Q_step1, Q_step2, centre_Q,
					commutator, m_eps, &m_xtalB);
		}
		else
		{
			auto dH_func = [this, ord_sign](const t_vec3_real& Q, const t_vec3_real& dQ) -> t_mat
			{
				return CalcHamiltonianDiff(Q + t_real(ord_sign)*GetOrderingWavevector(), dQ, use_site_phases, &Q);
			};

			return berry_curvatures_diff<
				t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
					evec_func, dH_func, Q, Q_step1, Q_step2, commutator, m_eps, &m_xtalB);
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
				this, static_cast<const std::vector<t_size>*>(nullptr), use_site_phases, ord_sign), ord_sign);

		// invalid
		if(ord_curv[ord_idx].size() != ord_flux[ord_idx].size())
			return std::make_tuple(t_vec{}, S, t_vec{});
		num_expected += ord_curv[ord_idx].size();
	}

	if(num_expected != num_bands)
		return std::make_tuple(t_vec{}, S, t_vec{});

	t_vec curv = tl2::zero<t_vec>(num_bands);
	t_vec flux = tl2::zero<t_vec>(num_bands);
	t_size ord_band[] = { 0, 0, 0 };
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
	t_size Q_grid_x, t_size Q_grid_y, std::vector<t_size> *groups,
	t_size num_threads, int calc_method) const
{
	// select default method
	if(calc_method < 0)
		calc_method = 2;

	constexpr const bool commutator = true;
	const bool use_site_phases = (calc_method != 0);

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

	if(calc_method == 0)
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

		return chern_numbers_grid<t_vec, t_vec3_real, t_mat, SofQE,
			t_cplx, t_real, t_size>(
				evec_func, Q_start, Q_dir1, Q_dir2,
				Q_grid_x, Q_grid_y,
				commutator, m_eps, groups,
				num_bands, num_threads);
	}
}



/**
 * thermal hall conductivity for a 2d surface
 */
MAGDYN_TEMPL
std::vector<t_real> MAGDYN_INST::CalcThermalHallConductivity(
	const t_vec3_real& Q_start, const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2,
	t_size Q_grid_x, t_size Q_grid_y, const std::vector<t_real>& Ts, t_size num_threads) const
{
	constexpr const bool centre_Q = true;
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
			<< "Thermal Hall conductivity calculation is not yet supported for incommensurate order."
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

	return thermal_hall_cond_grid<
		t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
			evec_func, Q_start, Q_dir1, Q_dir2, Q_grid_x, Q_grid_y,
			centre_Q, commutator, Ts, m_eps, num_threads);
}



/**
 * thermal hall conductivity for a 3d volume
 */
MAGDYN_TEMPL
std::vector<MAGDYN_TYPE::t_vec3_real> MAGDYN_INST::CalcThermalHallConductivity3d(const t_vec3_real& Q_start,
	const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2, const t_vec3_real& Q_dir3,
	t_size Q_grid_x, t_size Q_grid_y, t_size Q_grid_z,
	const std::vector<t_real>& Ts, t_size num_threads) const
{
	constexpr const bool centre_Q = true;
	constexpr const bool commutator = true;
	constexpr const bool use_site_phases = true;

	//SetUniteDegenerateEnergies(false);
	if(m_unite_degenerate_energies)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Merging of degeneracies has to be disabled for topological calculations."
			<< std::endl;
		return std::vector<t_vec3_real>{};
	}

	if(IsIncommensurate())
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Thermal Hall conductivity calculation is not yet supported for incommensurate order."
			<< std::endl;
		return std::vector<t_vec3_real>{};
	}

	if(tl2::count_bz<t_vec3_real>(Q_dir1, Q_dir2, Q_dir3, m_eps).first == 0)
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Thermal Hall conductivity calculation needs a full Brillouin zone."
			<< std::endl;
		return std::vector<t_vec3_real>{};
	}

	auto evec_func = get_evecmat_func<t_mat, t_vec, t_vec3_real>(
		this, static_cast<const std::vector<t_size>*>(nullptr), use_site_phases);

	return thermal_hall_cond_grid_3d<
		t_vec, t_vec3_real, t_mat, t_mat33_real, SofQE, t_cplx, t_real, t_size>(
			evec_func, Q_start, Q_dir1, Q_dir2, Q_dir3, Q_grid_x, Q_grid_y, Q_grid_z,
			centre_Q, commutator, Ts, m_eps, &m_xtalB, num_threads);
}
// --------------------------------------------------------------------


#endif
