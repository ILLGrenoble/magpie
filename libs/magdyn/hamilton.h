/**
 * magnetic dynamics -- hamiltonian
 * @author Tobias Weber <tweber@ill.fr>
 * @date 2022 - 2026
 * @license GPLv3, see 'LICENSE' file
 *
 * References:
 *   - (Toth 2015) S. Toth and B. Lake, J. Phys.: Condens. Matter 27 166002 (2015):
 *                 https://doi.org/10.1088/0953-8984/27/16/166002
 *                 https://arxiv.org/abs/1402.6069
 *   - (Heinsdorf 2021) N. Heinsdorf, manual example calculation for a simple
 *                      ferromagnetic case, personal communications, 2021/2022.
 *
 * @desc This file implements the formalism given by (Toth 2015).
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

#ifndef __MAGDYN_HAM_H__
#define __MAGDYN_HAM_H__


#include "tlibs2/libs/units.h"

#include "magdyn.h"


// --------------------------------------------------------------------
// calculation functions for interaction matrix and hamiltonian
// --------------------------------------------------------------------

/**
 * calculate the real-space interaction matrix J of
 * equations (10) - (13) from (Toth 2015)
 */
MAGDYN_TEMPL
MAGDYN_INST::t_mat33 MAGDYN_INST::CalcRealJ(const MAGDYN_TYPE::ExchangeTerm& term) const
{
	// symmetric part of the exchange interaction matrix, see (Toth 2015) p. 2
	t_mat33 J = tl2::diag<t_mat33>(
		tl2::create<t_vec3>({ term.J_calc, term.J_calc, term.J_calc }));

	// dmi as anti-symmetric part of interaction matrix
	// using a cross product matrix, see (Toth 2015) p. 2
	if(term.dmi_calc)
		J += tl2::skewsymmetric<t_mat33, t_vec3>(-(*term.dmi_calc));

	// general J matrix
	if(term.Jgen_calc)
		J += t_mat33{*term.Jgen_calc};

	// incommensurate case: rotation wrt magnetic unit cell
	// equations (21), (6), (2) as well as section 10 from (Toth 2015)
	if(IsIncommensurate())
	{
		const t_real rot_UC_angle =
			tl2::twopi<t_real> * tl2::inner<t_vec3_real>(*m_ordering, term.dist_calc);

		if(!tl2::equals_0<t_real>(rot_UC_angle, m_eps))
		{
			t_mat33 rot_UC = tl2::convert<t_mat33>(
				tl2::rotation<t_mat33_real, t_vec3_real>(
					m_rotaxis, rot_UC_angle));
			J *= rot_UC;

#ifdef __MAGDYN_DEBUG_OUTPUT__
			std::cout << "Coupling " << term.name << ": rot_UC =\n";
			tl2::niceprint(std::cout, rot_UC, 1e-4, 4);
#endif
		}
	}

#ifdef __MAGDYN_DEBUG_OUTPUT__
	std::cout << "Coupling " << term.name << ": J =\n";
	tl2::niceprint(std::cout, J, 1e-4, 4);
#endif

	return J;
}



/**
 * calculate the Q-independent parts of the
 * reciprocal interaction matrices J(Q) and J(-Q) of
 * equations (12) and (14) from (Toth 2015)
 */
MAGDYN_TEMPL
MAGDYN_TYPE::t_Jmap
MAGDYN_INST::CalcReciprocalJs() const
{
	t_Jmap J_Q0{};

	t_size num_sites = GetMagneticSitesCount();
	std::vector<bool> sites_ok;
	sites_ok.reserve(num_sites);
	for(t_size site_idx = 0; site_idx < num_sites; ++site_idx)
		sites_ok.push_back(CheckMagneticSite(site_idx));

	// iterate couplings to pre-calculate corresponding J matrices
	for(const ExchangeTerm& term : GetExchangeTerms())
	{
		// insert or add an exchange matrix at the given site indices
		auto insert_or_add = [](t_Jmap& J, const t_indices& indices, const t_mat33& J33)
		{
			if(auto iter = J.find(indices); iter != J.end())
				iter->second += J33;
			else
				J.emplace(std::move(std::make_pair(indices, J33)));
		};

		if(term.site1_calc >= num_sites || !sites_ok[term.site1_calc])
		{
			using namespace tl2_ops;
			MAGDYN_CERR_OPT << "Magdyn error: Invalid site " << term.site1_calc
				<< "." << std::endl;
			continue;
		}
		if(term.site2_calc >= num_sites || !sites_ok[term.site2_calc])
		{
			using namespace tl2_ops;
			MAGDYN_CERR_OPT << "Magdyn error: Invalid site " << term.site2_calc
				<< "." << std::endl;
			continue;
		}

		const t_indices indices = std::make_pair(term.site1_calc, term.site2_calc);
		const t_indices indices_t = std::make_pair(term.site2_calc, term.site1_calc);

		// symmetry: equation (15) from (Toth 2015)
		insert_or_add(J_Q0, indices, term.J_real);
		insert_or_add(J_Q0, indices_t, tl2::herm(term.J_real));
	}  // end of iteration over couplings

#ifdef __MAGDYN_DEBUG_OUTPUT__
	for(const auto& pair : J_Q0)
	{
		std::cout << "Coupling J_Q0[" << pair.first.first << ", " << pair.first.second << "] =\n";
		tl2::niceprint(std::cout, pair.second, 1e-4, 4);
	}
#endif

	return J_Q0;
}



/**
 * calculate the Q-dependent parts of the
 * reciprocal interaction matrices J(Q) and J(-Q) of
 * equations (12) and (14) from (Toth 2015)
 */
MAGDYN_TEMPL
MAGDYN_TYPE::t_Jmap
MAGDYN_INST::CalcReciprocalJs(const t_vec3_real& Qvec) const
{
	t_Jmap J_Q{};

	// iterate couplings to pre-calculate corresponding J matrices
	for(const ExchangeTerm& term : GetExchangeTerms())
	{
		// insert or add an exchange matrix at the given site indices
		auto insert_or_add = [](t_Jmap& J, const t_indices& indices, const t_mat33& J33)
		{
			if(auto iter = J.find(indices); iter != J.end())
				iter->second += J33;
			else
				J.emplace(std::move(std::make_pair(indices, J33)));
		};

		const t_indices indices = std::make_pair(term.site1_calc, term.site2_calc);
		const t_indices indices_t = std::make_pair(term.site2_calc, term.site1_calc);

		// get J in reciprocal space by fourier trafo
		// equations (14), (12), (11), and (52) from (Toth 2015)
		const t_mat33 J_fourier = term.J_real * std::exp(m_phase_sign * s_imag * tl2::twopi<t_real> *
			tl2::inner<t_vec3_real>(term.dist_calc, Qvec));

		// symmetry: equation (15) from (Toth 2015)
		insert_or_add(J_Q, indices, J_fourier);
		insert_or_add(J_Q, indices_t, tl2::herm(J_fourier));
	}  // end of iteration over couplings

#ifdef __MAGDYN_DEBUG_OUTPUT__
	using namespace tl2_ops;
	std::cout << "Q = " << Qvec << "\n";
	for(const auto& pair : J_Q)
	{
		std::cout << "Coupling J_Q[" << pair.first.first << ", " << pair.first.second << "] =\n";
		tl2::niceprint(std::cout, pair.second, 1e-4, 4);
	}
#endif

	return J_Q;
}



/**
 * get energy term for external field
 * @note implements equation (28) from (Toth 2015)
 */
MAGDYN_TEMPL
t_cplx MAGDYN_INST::CalcFieldEnergy(t_size site_idx) const
{
	bool use_field = !tl2::equals_0<t_real>(m_field.mag, m_eps) && m_field.dir;
	if(!use_field)
		return 0.;

	const MagneticSite& s_i = GetMagneticSite(site_idx);
	const t_vec3& gv = s_i.ge_trafo_z_calc;;

	t_vec3_real field = -GetExternalFieldLab();
	const t_cplx Bgv = tl2::inner_noconj<t_vec3>(tl2::convert<t_vec3>(field), gv);

/*
	t_vec3_real v_i_invA = m_xtalA * std::get<0>(
		tl2::split_cplx<t_vec3, t_vec3_real>(s_i.trafo_z_calc));
	v_i_invA /= tl2::norm(v_i_invA);
	const t_vec3 gv = (*s_i.g_e) * tl2::convert<t_vec3>(v_i_invA);

	const t_cplx Bgv = tl2::inner_noconj<t_vec3>(field_invA, gv);
*/

	// bohr magneton in [meV/T]
	constexpr const t_real muB = tl2::mu_B<t_real>
		/ tl2::meV<t_real> * tl2::tesla<t_real>;

	return muB * Bgv;
}



/**
 * get the hamiltonian at the given momentum
 * @note implements the formalism given by (Toth 2015)
 * @note a first version for a simplified ferromagnetic dispersion was based on (Heinsdorf 2021)
 */
MAGDYN_TEMPL
t_mat MAGDYN_INST::CalcHamiltonian(const t_vec3_real& Qvec) const
{
	const t_size N = GetMagneticSitesCount();
	if(N == 0)
		return t_mat{};

	// build the interaction matrices J(Q) and J(-Q) of
	// equations (12) and (14) from (Toth 2015)
	t_Jmap _J_Q0;
	if(!m_J_Q0_valid)
	{
		using namespace tl2_ops;
		MAGDYN_CERR_OPT << "Magdyn warning: Q-independent reciprocal Js were not pre-calculated"
			<< " at Q = " << Qvec << "." << std::endl;
		_J_Q0 = CalcReciprocalJs();
	}
	const t_Jmap& J_Q0 = m_J_Q0_valid ? m_J_Q0 : _J_Q0;
	const t_Jmap J_Q = CalcReciprocalJs(Qvec);

	// create the hamiltonian of equation (25) and (26) from (Toth 2015)
	const t_size num_branches = 2*N;
	t_mat H = tl2::zero<t_mat>(num_branches, num_branches);

	// iterate magnetic sites
	for(t_size i = 0; i < N; ++i)
	{
		const MagneticSite& s_i = GetMagneticSite(i);

		// get the pre-calculated u and v vectors for the commensurate case
		const t_vec3& u_i  = s_i.trafo_plane_calc;
		const t_vec3& uc_i = s_i.trafo_plane_conj_calc;  // = u*_i
		const t_vec3& v_i  = s_i.trafo_z_calc;

		for(t_size j = 0; j < N; ++j)
		{
			const MagneticSite& s_j = GetMagneticSite(j);

			// get the pre-calculated u and v vectors for the commensurate case
			const t_vec3& u_j  = s_j.trafo_plane_calc;
			const t_vec3& uc_j = s_j.trafo_plane_conj_calc;  // = u*_j
			const t_vec3& v_j  = s_j.trafo_z_calc;

			// get the pre-calculated exchange matrices for the (i, j) coupling
			const t_indices indices_ij = std::make_pair(i, j);
			const t_mat33* J_Q33 = nullptr;
			const t_mat33* J_Q033 = nullptr;
			if(auto iter = J_Q.find(indices_ij); iter != J_Q.end())
				J_Q33 = &iter->second;
			if(auto iter = J_Q0.find(indices_ij); iter != J_Q0.end())
				J_Q033 = &iter->second;

			if(J_Q33)
			{
				// equation (26) from (Toth 2015)
				const t_real S_mag = 0.5 * std::sqrt(s_i.spin_mag_calc * s_j.spin_mag_calc);

				H(    i,     j) += S_mag * tl2::inner<t_vec3>(uc_i, (*J_Q33) * uc_j);  // b_i+ b_j terms
				H(N + i, N + j) += S_mag * tl2::inner<t_vec3>(u_i,  (*J_Q33) * u_j);   // b_i b_j+ terms
				H(    i, N + j) += S_mag * tl2::inner<t_vec3>(uc_i, (*J_Q33) * u_j);   // b_i+ b_j+ terms
			}

			if(J_Q033)
			{
				// equation (26) from (Toth 2015)
				t_cplx c = s_j.spin_mag_calc * tl2::inner_noconj<t_vec3>(v_i, (*J_Q033) * v_j);

				H(    i,     i) -= c;
				H(N + i, N + i) -= c;
			}
		}  // end of iteration over j sites

		// include external field, equation (28) from (Toth 2015)
		t_cplx field_energy = CalcFieldEnergy(i);
		H(    i,     i) -= field_energy;
		H(N + i, N + i) -= std::conj(field_energy);
	}  // end of iteration over i sites

	// equation (25) from (Toth 2015)
	tl2::set_submat(H, tl2::herm(tl2::submat(H, 0, N, N, N)), N, 0);

#ifdef __MAGDYN_DEBUG_OUTPUT__
	using namespace tl2_ops;
	std::cout << "H[ Q = " << Qvec << " ] =\n";
	tl2::niceprint(std::cout, H, 1e-4, 4);
#endif
	return H;
}



/**
 * get the differentiated hamiltonian, ∂H/∂Q, at the given momentum Q
 * @see equations (11)-(15), (25)-(26), and (52) from (Toth 2015)
 */
MAGDYN_TEMPL
t_mat MAGDYN_INST::CalcHamiltonianDiff(const t_vec3_real& Qvec, const t_vec3_real& dQ,
	bool use_site_phases, const t_vec3_real* Qvec_central) const
{
	const t_size N = GetMagneticSitesCount();
	if(N == 0)
		return t_mat{};

	// create the differentiated hamiltonian of equation (25) and (26) from (Toth 2015)
	const t_size num_branches = 2*N;
	t_mat dH = tl2::zero<t_mat>(num_branches, num_branches);

	for(const ExchangeTerm& term : GetExchangeTerms())
	{
		const t_size i = term.site1_calc;
		const t_size j = term.site2_calc;
		if(i >= N || j >= N)
			continue;

		// equations (12) and (14) from (Toth 2015)
		t_vec3_real dist_calc = term.dist_calc;
		t_real dist_phase = tl2::inner<t_vec3_real>(dist_calc, Qvec);

		const MagneticSite& s_i = GetMagneticSite(i);
		const MagneticSite& s_j = GetMagneticSite(j);

		if(use_site_phases)
		{
			dist_calc += s_j.pos_calc - s_i.pos_calc;
			dist_phase += tl2::inner<t_vec3_real>(s_j.pos_calc - s_i.pos_calc, Qvec_central ? (*Qvec_central) : Qvec);
		}

		// equations (14), (12), (11), and (52) from (Toth 2015)
		t_mat33 dJ_fourier = term.J_real * std::exp(m_phase_sign * s_imag * tl2::twopi<t_real> * dist_phase);
		dJ_fourier *= m_phase_sign * s_imag * tl2::twopi<t_real> * tl2::inner<t_vec3_real>(dist_calc, dQ);
		t_mat33 dJh_fourier = tl2::herm(dJ_fourier);

		// get the pre-calculated u and v vectors for the commensurate case
		const t_vec3& u_i  = s_i.trafo_plane_calc;
		const t_vec3& u_j  = s_j.trafo_plane_calc;
		const t_vec3& uc_i = s_i.trafo_plane_conj_calc;
		const t_vec3& uc_j = s_j.trafo_plane_conj_calc;

		// equation (26) from (Toth 2015)
		t_real S_mag = 0.5 * std::sqrt(s_i.spin_mag_calc * s_j.spin_mag_calc);

		dH(    i,     j) += S_mag * tl2::inner<t_vec3>(uc_i, dJ_fourier * uc_j);  // b_i+ b_j terms
		dH(N + i, N + j) += S_mag * tl2::inner<t_vec3>(u_i,  dJ_fourier * u_j);   // b_i b_j+ terms
		dH(    i, N + j) += S_mag * tl2::inner<t_vec3>(uc_i, dJ_fourier * u_j);   // b_i+ b_j+ terms

		// symmetry: equation (15) from (Toth 2015)
		dH(    j,     i) += S_mag * tl2::inner<t_vec3>(uc_j, dJh_fourier * uc_i); // b_j+ b_i terms
		dH(N + j, N + i) += S_mag * tl2::inner<t_vec3>(u_j,  dJh_fourier * u_i);  // b_j b_i+ terms
		dH(    j, N + i) += S_mag * tl2::inner<t_vec3>(uc_j, dJh_fourier * u_i);  // b_j+ b_i+ terms
	}  // end of iteration over couplings

	// equation (25) from (Toth 2015)
	tl2::set_submat(dH, tl2::herm(tl2::submat(dH, 0, N, N, N)), N, 0);
	return dH;
}



/**
 * get the energies from a hamiltonian
 * @note implements the formalism given by (Toth 2015)
 */
MAGDYN_TEMPL
MAGDYN_TYPE::SofQE MAGDYN_INST::CalcEnergiesFromHamiltonian(
	const t_mat& _H, const t_vec3_real& Qvec, bool only_energies,
	const t_vec3_real* Qvec_central) const
{
	SofQE S;
	S.Q_rlu = Qvec;
	S.Q_invA = m_xtalB * Qvec;
	S.H = _H;

	if(Qvec_central)
	{
		// differs for the incommensurate case
		S.Q_central_rlu = *Qvec_central;
		S.Q_central_invA = m_xtalB * (*Qvec_central);
	}
	else
	{
		// identical for the commensurate case
		S.Q_central_rlu = S.Q_rlu;
		S.Q_central_invA = S.Q_invA;
	}

	using namespace tl2_ops;
	const t_size N = GetMagneticSitesCount();
	const t_size H_size = S.H.size1();
	if(N == 0 || H_size == 0 || S.H.size2() == 0)
		return S;

	// equation (30) from (Toth 2015), to ensure correct commutators
	/*const t_size num_branches = 2*N;
	S.comm = tl2::unit<t_mat>(num_branches);
	for(t_size i = N; i < num_branches; ++i)
		S.comm(i, i) = -1.;*/

	// equation (31) from (Toth 2015)
	t_size chol_try = 0;
	bool chol_failed = false;
	for(; chol_try < m_tries_chol; ++chol_try)
	{
		// cholesky decomposition into upper triangular matrix: S.H = _C^H _C
		const auto [chol_ok, _C] = tl2_la::chol<t_mat>(S.H);

		if(chol_ok)
		{
			S.H_triag = std::move(_C);
			break;
		}

		if(chol_try >= m_tries_chol - 1)
		{
			S.H_triag = std::move(_C);
			chol_failed = true;
			break;
		}

		// try forcing the hamiltonian to be positive definite
		for(t_size i = 0; i < H_size; ++i)
			S.H(i, i) += m_delta_chol;
	}

	if(chol_failed || S.H_triag.size1() == 0 || S.H_triag.size2() == 0)
	{
		chol_failed = true;
		S.H_triag = tl2::unit<t_mat>(H_size);

		MAGDYN_CERR_OPT << "Magdyn error: Invalid Cholesky decomposition"
			<< " after " << chol_try << " correction(s)"
			<< " at Q = " << Qvec << ":"
			<< " Hamiltonian is not Hermitian and positive-definite."
			<< std::endl;

		if(m_fail_wrong_chol)
			return S;
	}

	if(m_perform_checks && chol_try > 0)
	{
		MAGDYN_CERR_OPT << "Magdyn warning: Needed " << chol_try
			<< " correction(s) to make Hamiltonian Hermitian and"
			<< " positive-definite for Cholesky decomposition"
			<< " at Q = " << Qvec << "." << std::endl;
	}

#ifdef __MAGDYN_DEBUG_OUTPUT__
	std::cout << "Upper-triangulised Hamiltonian:\n";
	tl2::niceprint(std::cout, S.H_triag, 1e-4, 4);
#endif

	// see p. 5 in (Toth 2015)
	if(!chol_failed)
	{
		//S.H_comm = S.H_triag * S.comm * tl2::herm<t_mat>(S.H_triag);
		S.H_comm = S.H_triag * mult_comm(tl2::herm<t_mat>(S.H_triag), true);
	}
	else
	{
		//S.H_comm = S.H * S.comm;  // try to approximate
		S.H_comm = mult_comm(S.H, false);
	}

	const bool is_herm = tl2::is_symm_or_herm<t_mat, t_real>(S.H_comm, m_eps);
	if(m_perform_checks && !is_herm)
	{
		MAGDYN_CERR_OPT << "Magdyn warning: Hamiltonian is not Hermitian"
			<< " at Q = " << Qvec << "." << std::endl;
	}

	// eigenvalues of the hamiltonian correspond to the energies
	const auto [evecs_ok, evals, evecs] =
		tl2_la::eigenvec<t_mat, t_vec, t_cplx, t_real>(
			S.H_comm, only_energies, is_herm, true);
	if(!evecs_ok)
	{
		MAGDYN_CERR_OPT << "Magdyn error: Eigensystem calculation failed"
			<< " at Q = " << Qvec << "." << std::endl;
		return S;
	}

	S.E_and_S.reserve(evals.size());

	// register energies and states
	for(t_size eval_idx = 0; eval_idx < evals.size(); ++eval_idx)
	{
		const t_cplx& eval = evals[eval_idx];
		const t_vec* evec = nullptr;
		if(!only_energies && eval_idx < evecs.size())
			evec = &evecs[eval_idx];

		if(m_perform_checks && !tl2::equals_0(eval.imag(), m_eps))
		{
			MAGDYN_CERR_OPT << "Magdyn warning: Remaining imaginary energy component at Q = "
				<< Qvec << " and E = " << eval
				<< "." << std::endl;
		}

		EnergyAndWeight EandS
		{
			.E = eval.real(),
			.state = evec ? *evec : t_vec{},
		};

		S.E_and_S.emplace_back(std::move(EandS));
	}

	// weight factors
	if(!only_energies)
	{
		bool corr_ok = CalcCorrelationsFromHamiltonian(S);
		if(!corr_ok)
		{
			MAGDYN_CERR_OPT << "Magdyn warning: Invalid correlations"
				<< " at Q = " << Qvec << "." << std::endl;
		}
	}

	return S;
}



/**
 * sort states by energies in descending order
 */
MAGDYN_TEMPL
void MAGDYN_INST::SortByEnergies(MAGDYN_TYPE::SofQE& S) const
{
	// get the sorting of the energies
	const std::vector<t_size> sorting = tl2::get_perm(S.E_and_S.size(),
		[&S](t_size idx1, t_size idx2) -> bool
	{
		return S.E_and_S[idx1].E > S.E_and_S[idx2].E;
	});

	S.E_and_S = tl2::reorder(S.E_and_S, sorting);
}
// --------------------------------------------------------------------

#endif
