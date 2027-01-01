/**
 * magnetic dynamics -- grid-based topological calculations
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

#ifndef __MAGDYN_TOPO_GRID_H__
#define __MAGDYN_TOPO_GRID_H__

#include <boost/asio.hpp>

#include <numeric>
#include <limits>
#include <thread>
#include <mutex>
#include <array>
#include <cmath>

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/phys.h"


namespace magdyn {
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
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::tuple<t_vec, t_S, t_vec> berry_curvatures_grid(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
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
	const t_size BANDS = evecs.size2();

	t_vec curvatures = tl2::zero<t_vec>(BANDS);
	t_vec berry_flux = tl2::zero<t_vec>(BANDS);

	if(BANDS == 0 || S.E_and_S.size() != BANDS)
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
			berry_flux[band2] = curv;
			curvatures[band2] = curv / Q_area;
			if(groups)
				(*groups)[band2] = band;
		}
	}

	berry_flux /= tl2::twopi<t_real>;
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
t_vec chern_numbers_grid(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_size Q_grid_x = 64, t_size Q_grid_y = 64, bool commutator = true,
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	std::vector<t_size> *groups = nullptr, t_size num_bands = 0, t_size num_threads = 0 /* automatic */)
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
		chern_nums[band] /= tl2::twopi<t_real> * t_real(num_bz);

	// should be integers
	return chern_nums;
}



/**
 * thermal hall conductivity for a single temperature
 * @see equs. 22 & 23 in (Matsumoto 2011)
 * @see (Matsumoto 2014)
 * @see https://en.wikipedia.org/wiki/Thermal_Hall_effect
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
t_real thermal_hall_cond_single_grid(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_size Q_grid_x = 64, t_size Q_grid_y = 64, bool centre_Q = true, bool commutator = true,
	t_real T = 10., t_real eps = std::numeric_limits<t_real>::epsilon())
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_mat<t_mat33_real> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// grid
	t_vec_real Q_step1 = Q_dir1 / t_real(Q_grid_x);
	t_vec_real Q_step2 = Q_dir2 / t_real(Q_grid_y);

	t_cplx cond = t_real(0.);
	for(t_size i = 0; i < Q_grid_x; ++i)
	{
		for(t_size j = 0; j < Q_grid_y; ++j)
		{
			t_vec_real Q = Q_start + Q_step1*t_real(i) + Q_step2*t_real(j);
			if(centre_Q)
				Q += Q_step1*t_real(0.5) + Q_step2*t_real(0.5);

			std::vector<t_size> groups;
			auto [ curvs, S, flux ] = berry_curvatures_grid<
				t_vec, t_vec_real, t_mat, t_mat33_real, t_S, t_cplx, t_real, t_size>(
					get_evecs, Q, Q_step1, Q_step2, centre_Q, commutator, eps, nullptr /*xtalB*/, &groups);

			t_size num_bands = S.E_and_S.size();
			if(num_bands == 0 || flux.size() != num_bands || groups.size() != num_bands)
				return g_invalid<t_cplx>;

			for(t_size band = 0; band < num_bands / 2; )  // ignore -E
			{
				t_size band_end = band + 1;
				for(; band_end < num_bands / 2 && groups[band_end] == groups[band]; ++band_end);

				t_real w = t_real(0);
				for(t_size band2 = band; band2 < band_end; ++band2)
				{
					if(S.E_and_S[band2].E <= t_real(0))
						continue;

					t_real bose_p = tl2::bose<t_real>(S.E_and_S[band2].E, T, false, false);
					t_real bose_m = tl2::bose<t_real>(-S.E_and_S[band2].E, T, false, false);

					constexpr const t_size iters = 256;
					w += bose_p * std::pow(S.E_and_S[band2].E / (T * tl2::kB<t_real> * tl2::kelvin<t_real>/tl2::meV<t_real>), t_real(2))
						- t_real(2)*tl2::polylog<t_real>(-t_real(1)/bose_m, 2, true, iters/*, eps*/);
				}  // band2

				cond -= w/t_real(band_end - band) * flux[band];

				band = band_end;
			}  // band
		}  // Q_grid_y
	}  // Q_grid_x

	t_size num_bz = std::max(tl2::count_bz<t_vec_real>(Q_dir1, Q_dir2, eps), t_size(1));
	cond *= T / t_real(num_bz);
	cond *= t_real(tl2::kB<t_real>/tl2::h<t_real>*tl2::kB<t_real>
		* tl2::kelvin<t_real>*tl2::kelvin<t_real> / tl2::watt<t_real>);

	return cond;
}



/**
 * thermal hall conductivity for multiple temperatures
 * @see equs. 22 & 23 in (Matsumoto 2011)
 * @see (Matsumoto 2014)
 * @see https://en.wikipedia.org/wiki/Thermal_Hall_effect
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::vector<t_real> thermal_hall_cond_grid(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2,
	t_size Q_grid_x = 64, t_size Q_grid_y = 64, bool centre_Q = true,
	bool commutator = true, const std::vector<t_real>& Ts = { 10. },
	t_real eps = std::numeric_limits<t_real>::epsilon(), t_size num_threads = 0 /* automatic */)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_mat<t_mat33_real> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// grid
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
				auto [ curvs, S, flux ] = berry_curvatures_grid<
					t_vec, t_vec_real, t_mat, t_mat33_real, t_S, t_cplx, t_real, t_size>(
						get_evecs, Q, Q_step1, Q_step2, centre_Q, commutator, eps, nullptr /*xtalB*/, &groups);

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
							if(S.E_and_S[band2].E <= t_real(0) || Ts[temp] <= t_real(0))
								continue;

							t_real bose_p = tl2::bose<t_real>(S.E_and_S[band2].E, Ts[temp], false, false);
							t_real bose_m = tl2::bose<t_real>(-S.E_and_S[band2].E, Ts[temp], false, false);

							constexpr const t_size iters = 256;
							w += bose_p * std::pow(S.E_and_S[band2].E / (Ts[temp] * tl2::kB<t_real> * tl2::kelvin<t_real>/tl2::meV<t_real>), t_real(2))
								- t_real(2)*tl2::polylog<t_real>(-t_real(1)/bose_m, 2, true, iters/*, eps*/);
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



/**
 * thermal hall conductivity for multiple temperatures, integrated in 3d
 * @see equs. 22 & 23 in (Matsumoto 2011)
 * @see (Matsumoto 2014)
 * @see https://en.wikipedia.org/wiki/Thermal_Hall_effect
 */
template<class t_vec, class t_vec_real, class t_mat, class t_mat33_real, class t_S,
	typename t_cplx = typename t_vec::value_type, typename t_real = typename t_cplx::value_type,
	typename t_size = std::size_t>
std::vector<t_vec_real> thermal_hall_cond_grid_3d(
	const std::function<std::tuple<t_mat, t_S>(const t_vec_real& Q, bool)>& get_evecs,
	const t_vec_real& Q_start, const t_vec_real& Q_dir1, const t_vec_real& Q_dir2, const t_vec_real& Q_dir3,
	t_size Q_grid_x = 32, t_size Q_grid_y = 32, t_size Q_grid_z = 32, bool centre_Q = true,
	bool commutator = true, const std::vector<t_real>& Ts = { 10. },
	t_real eps = std::numeric_limits<t_real>::epsilon(),
	const t_mat33_real* xtalB = nullptr, t_size num_threads = 0 /* automatic */)
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_mat<t_mat33_real> && tl2::is_vec<t_vec> && tl2::is_vec<t_vec_real>
#endif
{
	// grid
	t_vec_real Q_steps[] = { Q_dir1 / t_real(Q_grid_x), Q_dir2 / t_real(Q_grid_y), Q_dir3 / t_real(Q_grid_z) };

	// determine number of threads
	if(num_threads == 0)
		num_threads = std::max<t_size>(1, std::thread::hardware_concurrency() / 2);

	// thread pool and tasks
	using t_pool = boost::asio::thread_pool;
	using t_task = std::packaged_task<std::vector<t_vec_real>()>;
	using t_taskptr = std::shared_ptr<t_task>;

	t_pool pool{num_threads};
	std::vector<t_taskptr> tasks;
	tasks.reserve(Q_grid_x);

	for(t_size i = 0; i < Q_grid_x; ++i)
	{
		auto task = [i, &Ts, &Q_start, &Q_steps, centre_Q, Q_grid_y, Q_grid_z, &get_evecs, eps, commutator]() -> std::vector<t_vec_real>
		{
			std::vector<t_vec_real> cond_part(Ts.size(), tl2::zero<t_vec_real>(3));

			for(t_size j = 0; j < Q_grid_y; ++j)
			for(t_size k = 0; k < Q_grid_z; ++k)
			{
				t_vec_real Q = Q_start + Q_steps[0]*t_real(i) + Q_steps[1]*t_real(j) + Q_steps[2]*t_real(k);
				if(centre_Q)
					Q += Q_steps[0]*t_real(0.5) + Q_steps[1]*t_real(0.5) + Q_steps[2]*t_real(0.5);

				for(t_size dim = 0; dim < 3; ++dim)
				{
					std::vector<t_size> groups;
					auto [ curvs, S, flux ] = berry_curvatures_grid<
						t_vec, t_vec_real, t_mat, t_mat33_real, t_S, t_cplx, t_real, t_size>(
							get_evecs, Q, Q_steps[(dim + 1) % 3], Q_steps[(dim + 2) % 3],
							centre_Q, commutator, eps, nullptr /*xtalB*/, &groups);

					const t_size num_bands = S.E_and_S.size();
					if(num_bands == 0 || flux.size() != num_bands || groups.size() != num_bands)
						return std::vector<t_vec_real>(Ts.size(), tl2::create_init<t_vec_real>(3, std::real(g_invalid<t_cplx>)));

					for(t_size band = 0; band < num_bands / 2; )  // ignore -E
					{
						t_size band_end = band + 1;
						for(; band_end < num_bands / 2 && groups[band_end] == groups[band]; ++band_end);

						for(t_size temp = 0; temp < Ts.size(); ++temp)
						{
							t_real w = t_real(0);
							for(t_size band2 = band; band2 < band_end; ++band2)
							{
								if(S.E_and_S[band2].E <= t_real(0) || Ts[temp] <= t_real(0))
									continue;

								t_real bose_p = tl2::bose<t_real>(S.E_and_S[band2].E, Ts[temp], false, false);
								t_real bose_m = tl2::bose<t_real>(-S.E_and_S[band2].E, Ts[temp], false, false);

								constexpr const t_size iters = 256;
								w += bose_p * std::pow(S.E_and_S[band2].E / (Ts[temp] * tl2::kB<t_real> * tl2::kelvin<t_real>/tl2::meV<t_real>), t_real(2))
									- t_real(2)*tl2::polylog<t_real>(-t_real(1)/bose_m, 2, true, iters/*, eps*/)
									+ tl2::pi<t_real>*tl2::pi<t_real>/t_real(3);
							}  // band2

							cond_part[temp][dim] -= w/t_real(band_end - band) * std::real(flux[band]);
						}  // T

						band = band_end;
					}  // band
				}  // dim
			}  // Q_grid_y, Q_grid_z

			return cond_part;
		};  // task

		t_taskptr taskptr = std::make_shared<t_task>(task);
		tasks.push_back(taskptr);
		boost::asio::post(pool, [taskptr]() { (*taskptr)(); });
	}  // Q_grid_x

	std::vector<t_vec_real>cond_dim(Ts.size(), tl2::zero<t_vec_real>(3));
	for(t_taskptr& task : tasks)
	{
		std::vector<t_vec_real> cond_part = task->get_future().get();
		for(t_size temp = 0; temp < Ts.size(); ++temp)
			cond_dim[temp] += cond_part[temp];
	}

	auto [ num_bz, bz_pos ] = tl2::count_bz<t_vec_real>(Q_dir1, Q_dir2, Q_dir3, eps);
	num_bz = std::max(num_bz, t_size(1));

	std::vector<t_vec_real> cond(Ts.size(), tl2::zero<t_vec_real>(3));
	for(t_size temp = 0; temp < Ts.size(); ++temp)
	{
		cond[temp] = (xtalB ? (*xtalB) * Q_dir1 : Q_dir1) * (cond_dim[temp][0] / t_real(Q_grid_x));
		cond[temp] += (xtalB ? (*xtalB) * Q_dir2 : Q_dir2) * (cond_dim[temp][1] / t_real(Q_grid_y));
		cond[temp] += (xtalB ? (*xtalB) * Q_dir3 : Q_dir3) * (cond_dim[temp][2] / t_real(Q_grid_z));

		cond[temp] *= Ts[temp] / t_real(num_bz) / tl2::twopi<t_real>;
		cond[temp] *= t_real(tl2::kB<t_real>/tl2::h<t_real>*tl2::kB<t_real>
			* tl2::kelvin<t_real>*tl2::kelvin<t_real> / tl2::watt<t_real>);
		if(!bz_pos)
			cond[temp] = -cond[temp];

		cond[temp] *= t_real(tl2::meter<t_real> / tl2::angstrom<t_real>);
	}

	return cond;
}
// --------------------------------------------------------------------
}  // namespace magdyn


#endif
