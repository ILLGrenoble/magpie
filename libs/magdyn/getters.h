/**
 * magnetic dynamics -- getters / setters / cleanup functions
 * @author Tobias Weber <tweber@ill.fr>
 * @date 2022 - 2026
 * @license GPLv3, see 'LICENSE' file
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

#ifndef __MAGDYN_GETTERS_H__
#define __MAGDYN_GETTERS_H__


#include "magdyn.h"
#include <ranges>


// --------------------------------------------------------------------
// cleanup functions
// --------------------------------------------------------------------
/**
 * clear all
 */
MAGDYN_TEMPL void MAGDYN_INST::Clear()
{
	ClearVariables();
	ClearMagneticSites();
	ClearExchangeTerms();
	ClearExternalField();
	ClearMagneticFormFactors();

	// clear temperature, -1: don't use
	m_temperature = -1.;

	// clear ordering wave vector
	m_ordering = std::nullopt;
	m_is_incommensurate = false;

	// reset rotation axis
	m_rotaxis = tl2::create<t_vec3_real>({ 1., 0., 0. });

	// clear crystal
	m_xtallattice[0] = m_xtallattice[1] = m_xtallattice[2] = 0.;
	m_xtalangles[0] = m_xtalangles[1] = m_xtalangles[2] = t_real(0.5) * tl2::pi<t_real>;
	m_xtalA = m_xtalAinv = tl2::unit<t_mat33_real>(3);
	m_xtalB = m_xtalBinv = tl2::unit<t_mat33_real>(3);
	m_xtalUB = /*m_xtalUBinv =*/ tl2::unit<t_mat33_real>(3);

	// clear scattering plane
	m_scatteringplane[0] = tl2::create<t_vec3_real>({ 1., 0., 0. });
	m_scatteringplane[1] = tl2::create<t_vec3_real>({ 0., 1., 0. });
	m_scatteringplane[2] = tl2::create<t_vec3_real>({ 0., 0., 1. });

	// unit cell extents
	m_uc_min = -0.5;
	m_uc_max = +0.5;

	// reciprocal Js
	m_J_Q0.clear();
	m_J_Q0_valid = false;
}



/**
 * clear all parser variables
 */
MAGDYN_TEMPL void MAGDYN_INST::ClearVariables()
{
	m_variables.clear();
}



/**
 * clear all magnetic sites
 */
MAGDYN_TEMPL void MAGDYN_INST::ClearMagneticSites()
{
	m_sites.clear();
}



/**
 * clear all couplings
 */
MAGDYN_TEMPL void MAGDYN_INST::ClearExchangeTerms()
{
	m_exchange_terms.clear();
}



/**
 * clear the external field settings
 */
MAGDYN_TEMPL void MAGDYN_INST::ClearExternalField()
{
	m_field.dir = std::nullopt;
	m_field.mag = 0.;
	m_field.align_spins = false;
	m_field.keep_spin_signs = false;
	m_field.align_ordering = false;
	m_field.xtal_sys = SYS_LAB;
}



/**
 * clear the magnetic form factors
 */
MAGDYN_TEMPL void MAGDYN_INST::ClearMagneticFormFactors()
{
	m_magffacts_version = increment_magffacts_version();
	m_magffacts.clear();
}
// --------------------------------------------------------------------



// --------------------------------------------------------------------
// getter
// --------------------------------------------------------------------
MAGDYN_TEMPL t_real MAGDYN_INST::GetEpsilon() const
{
	return m_eps;
}


MAGDYN_TEMPL int MAGDYN_INST::GetPrecision() const
{
	return m_prec;
}


MAGDYN_TEMPL std::pair<t_real, t_real> MAGDYN_INST::GetUnitCellExtents() const
{
	return std::make_pair(m_uc_min, m_uc_max);
}



MAGDYN_TEMPL const MAGDYN_TYPE::Variables& MAGDYN_INST::GetVariables() const
{
	return m_variables;
}


MAGDYN_TEMPL const MAGDYN_TYPE::MagneticSites& MAGDYN_INST::GetMagneticSites() const
{
	return m_sites;
}


MAGDYN_TEMPL MAGDYN_TYPE::MagneticSites& MAGDYN_INST::GetMagneticSites()
{
	return m_sites;
}


MAGDYN_TEMPL t_size MAGDYN_INST::GetMagneticSitesCount(
	bool dont_count_equivalent, bool ignore_symidx0) const
{
	if(!dont_count_equivalent)
	{
		if(ignore_symidx0)
		{
			t_size num = 0;
			for(const MagneticSite& site : GetMagneticSites())
			{
				if(site.sym_idx == 0)
					continue;
				++num;
			}
			return num;
		}
		else
		{
			// count all sites
			return m_sites.size();
		}
	}
	else
	{
		// only count unique sites
		t_size count = 0;
		std::unordered_set<t_size> seen_sym_indices;

		for(const MagneticSite& site : GetMagneticSites())
		{
			if(site.sym_idx == 0)
				continue;
			if(seen_sym_indices.find(site.sym_idx) != seen_sym_indices.end())
				continue;

			++count;
			seen_sym_indices.insert(site.sym_idx);
		}

		return count;
	}
}


MAGDYN_TEMPL const MAGDYN_TYPE::ExchangeTerms& MAGDYN_INST::GetExchangeTerms() const
{
	return m_exchange_terms;
}


MAGDYN_TEMPL MAGDYN_TYPE::ExchangeTerms& MAGDYN_INST::GetExchangeTerms()
{
	return m_exchange_terms;
}


MAGDYN_TEMPL t_size MAGDYN_INST::GetExchangeTermsCount(bool dont_count_equivalent) const
{
	if(!dont_count_equivalent)
	{
		// count all terms
		return m_exchange_terms.size();
	}
	else
	{
		// only count unique terms
		t_size count = 0;
		std::unordered_set<t_size> seen_sym_indices;

		for(const ExchangeTerm& term : GetExchangeTerms())
		{
			if(seen_sym_indices.find(term.sym_idx) != seen_sym_indices.end())
				continue;

			++count;
			seen_sym_indices.insert(term.sym_idx);
		}

		return count;
	}
}


MAGDYN_TEMPL t_size MAGDYN_INST::GetExpectedBandsCount(bool only_creation) const
{
	t_size expected_bands = GetMagneticSitesCount();

	if(!only_creation)
		expected_bands *= 2;
	if(IsIncommensurate())
		expected_bands *= std::ranges::count(GetCalcHamiltonian(), true);

	return expected_bands;
}


MAGDYN_TEMPL const MAGDYN_TYPE::ExternalField& MAGDYN_INST::GetExternalField() const
{
	return m_field;
}


MAGDYN_TEMPL const MAGDYN_INST::t_vec3_real& MAGDYN_INST::GetRotationAxis() const
{
	return m_rotaxis;
}


MAGDYN_TEMPL const typename MAGDYN_INST::t_vec3_real& MAGDYN_INST::GetOrderingWavevector() const
{
	if(m_ordering)
		return *m_ordering;

	static const t_vec3_real zero = tl2::zero<t_vec3_real>(3);
	return zero;
}


MAGDYN_TEMPL
std::array<bool, 3> MAGDYN_INST::GetCalcHamiltonian() const
{
	return std::array<bool, 3>{ m_calc_H, m_calc_Hp, m_calc_Hm };
}


/**
 * get the number of times the term distances correspond to a full helix rotation?
 */
MAGDYN_TEMPL std::optional<t_size> MAGDYN_INST::GetFullOrderingRotation(t_size max_times) const
{
	for(t_size times = 1; times <= max_times; ++times)
	{
		bool no_mismatch = true;
		for(const ExchangeTerm& term : GetExchangeTerms())
		{
			t_vec3_real dist = term.dist_calc * t_real(times);
			t_real total_rotations = tl2::inner(GetOrderingWavevector(), dist);

			if(!tl2::equals_0(total_rotations - std::round(total_rotations), m_eps))
			{
				no_mismatch = false;
				continue;
			}
		}

		if(no_mismatch)
			return times;
	}

	return std::nullopt;
}


MAGDYN_TEMPL t_real MAGDYN_INST::GetTemperature() const
{
	return m_temperature;
}


MAGDYN_TEMPL t_real MAGDYN_INST::GetBoseCutoffEnergy() const
{
	return m_bose_cutoff;
}


MAGDYN_TEMPL const std::string& MAGDYN_INST::GetMagneticFormFactor(t_size idx) const
{
	static std::string empty = "";
	if(idx >= m_magffacts.size())
		return empty;

	return m_magffacts[idx].GetExprString();
}


MAGDYN_TEMPL t_size MAGDYN_INST::GetMagneticFormFactorCount() const
{
	return m_magffacts.size();
}


MAGDYN_TEMPL const typename MAGDYN_INST::t_mat33_real& MAGDYN_INST::GetCrystalATrafo(bool inv) const
{
	return inv ? m_xtalAinv : m_xtalA;
}


MAGDYN_TEMPL const typename MAGDYN_INST::t_mat33_real& MAGDYN_INST::GetCrystalBTrafo(bool inv) const
{
	return inv ? m_xtalBinv : m_xtalB;
}


MAGDYN_TEMPL const typename MAGDYN_INST::t_mat33_real& MAGDYN_INST::GetCrystalUBTrafo() const
{
	return m_xtalUB;
}



MAGDYN_TEMPL const MAGDYN_TYPE::MagneticSite&
MAGDYN_INST::GetMagneticSite(t_size idx) const
{
	if(!CheckMagneticSite(idx))
	{
		static MagneticSite null_site{};
		return null_site;
	}

	return m_sites[idx];
}


MAGDYN_TEMPL MAGDYN_TYPE::MagneticSite&
MAGDYN_INST::GetMagneticSite(t_size idx)
{
	if(!CheckMagneticSite(idx))
	{
		static MagneticSite null_site{};
		return null_site;
	}

	return m_sites[idx];
}


MAGDYN_TEMPL const MAGDYN_TYPE::ExchangeTerm&
MAGDYN_INST::GetExchangeTerm(t_size idx) const
{
	if(!CheckExchangeTerm(idx))
	{
		static ExchangeTerm null_term{};
		return null_term;
	}

	return m_exchange_terms[idx];
}


MAGDYN_TEMPL MAGDYN_TYPE::ExchangeTerm&
MAGDYN_INST::GetExchangeTerm(t_size idx)
{
	if(!CheckExchangeTerm(idx))
	{
		static ExchangeTerm null_term{};
		return null_term;
	}

	return m_exchange_terms[idx];
}


MAGDYN_TEMPL bool MAGDYN_INST::IsIncommensurate() const
{
	return m_ordering && (m_is_incommensurate || m_force_incommensurate);
}



MAGDYN_TEMPL bool MAGDYN_INST::GetSilent() const
{
	return m_silent;
}



MAGDYN_TEMPL bool MAGDYN_INST::GetPerformChecks() const
{
	return m_perform_checks;
}



MAGDYN_TEMPL t_real MAGDYN_INST::GetPhaseSign() const
{
	return m_phase_sign;
}



/**
 * get number of magnetic sites with the given name (to check if the name is unique)
 */
MAGDYN_TEMPL std::vector<const MAGDYN_TYPE::MagneticSite*>
MAGDYN_INST::FindMagneticSites(const std::string& name) const
{
	std::vector<const MagneticSite*> sites;

	for(const MagneticSite& site : GetMagneticSites())
	{
		if(site.name == name)
			sites.push_back(&site);
	}

	return sites;
}



/**
 * get magnetic site with the given name
 */
MAGDYN_TEMPL const MAGDYN_TYPE::MagneticSite*
MAGDYN_INST::FindMagneticSite(const std::string& name) const
{
	for(const MagneticSite& site : GetMagneticSites())
	{
		if(site.name == name)
			return &site;
	}

	return nullptr;
}



/**
 * get the index of a magnetic site from its name
 */
MAGDYN_TEMPL t_size MAGDYN_INST::GetMagneticSiteIndex(const std::string& name) const
{
	// try to find the site index by name
	for(t_size idx = 0; idx < GetMagneticSitesCount(); ++idx)
	{
		if(GetMagneticSite(idx).name == name)
			return idx;
	}

	// alternatively try to parse the expression for the index
	tl2::ExprParser<t_size> parser;
	parser.SetInvalid0(false);
	parser.SetAutoregisterVariables(false);
	if(parser.parse_noexcept(name))
	{
		if(t_size idx = parser.eval_noexcept(); idx < GetMagneticSitesCount())
			return idx;
	}
	else
	{
		MAGDYN_CERR_OPT << "Magdyn error: "
			<< "Invalid site name \"" << name << "\"."
			<< std::endl;
	}

	// nothing found: return invalid index
	return GetMagneticSitesCount();
}



/**
 * get the index of an exchange term from its name
 */
MAGDYN_TEMPL t_size MAGDYN_INST::GetExchangeTermIndex(const std::string& name) const
{
	// try to find the term index by name
	for(t_size idx = 0; idx < GetExchangeTermsCount(); ++idx)
	{
		if(GetExchangeTerm(idx).name == name)
			return idx;
	}

	// alternatively try to parse the expression for the index
	tl2::ExprParser<t_size> parser;
	parser.SetInvalid0(false);
	parser.SetAutoregisterVariables(false);
	if(parser.parse_noexcept(name))
	{
		if(t_size idx = parser.eval_noexcept(); idx < GetExchangeTermsCount())
			return idx;
	}
	else
	{
		MAGDYN_CERR_OPT << "Magdyn error: Invalid coupling name \"" << name << "\"."
			<< std::endl;
	}

	// nothing found: return invalid index
	return GetExchangeTermsCount();
}



MAGDYN_TEMPL std::vector<typename MAGDYN_INST::t_vec4_real>
MAGDYN_INST::GetMagneticSitePositionsHom() const
{
	std::vector<t_vec4_real> sites;
	sites.reserve(GetMagneticSitesCount());

	for(const MagneticSite& site : GetMagneticSites())
		sites.emplace_back(to_4vec<t_vec4_real>(site.pos_calc, 1.));

	return sites;
}



MAGDYN_TEMPL std::vector<typename MAGDYN_INST::t_vec3_real>
MAGDYN_INST::GetMagneticSitePositions() const
{
	std::vector<t_vec3_real> sites;
	sites.reserve(GetMagneticSitesCount());

	for(const MagneticSite& site : GetMagneticSites())
		sites.push_back(site.pos_calc);

	return sites;
}



MAGDYN_TEMPL std::vector<t_real> MAGDYN_INST::GetCrystalLattice() const
{
	return std::vector<t_real>{{
		m_xtallattice[0], m_xtallattice[1], m_xtallattice[2],
		m_xtalangles[0], m_xtalangles[1], m_xtalangles[2]
	}};
}



MAGDYN_TEMPL const typename MAGDYN_INST::t_vec3_real* MAGDYN_INST::GetScatteringPlane() const
{
	return m_scatteringplane;
}



/**
 * get the needed supercell ranges from the exchange terms
 */
MAGDYN_TEMPL std::tuple<typename MAGDYN_INST::t_vec3_real, typename MAGDYN_INST::t_vec3_real>
MAGDYN_INST::GetSupercellMinMax() const
{
	t_vec3_real min = tl2::zero<t_vec3_real>(3);
	t_vec3_real max = tl2::zero<t_vec3_real>(3);

	for(const ExchangeTerm& term : GetExchangeTerms())
	{
		for(std::uint8_t i = 0; i < 3; ++i)
		{
			min[i] = std::min(min[i], term.dist_calc[i]);
			max[i] = std::max(max[i], term.dist_calc[i]);
		}
	}

	return std::make_tuple(min, max);
}



/**
 * local basis for the site spins
 */
MAGDYN_TEMPL t_mat MAGDYN_INST::GetSiteTrafo(bool include_z) const
{
	const t_size N = GetMagneticSitesCount();

	t_size cols = include_z ? 3 : 2;
	t_mat rot = tl2::zero<t_mat>(3*N, cols*N);

	for(t_size site_idx = 0; site_idx < N; ++site_idx)
	{
		const MagneticSite& s = GetMagneticSite(site_idx);
		auto [x, y] = tl2::split_cplx<t_vec3, t_vec3_real>(s.trafo_plane_calc);
		x /= tl2::norm(x);
		y /= tl2::norm(y);

		for(t_size comp = 0; comp < x.size(); ++comp)
		{
			rot(3*site_idx + comp, cols*site_idx + 0) = x[comp];
			rot(3*site_idx + comp, cols*site_idx + 1) = y[comp];
			if(include_z)
				rot(3*site_idx + comp, cols*site_idx + 2) = s.trafo_z_calc[comp];
		}
	}

	return rot;
}
// --------------------------------------------------------------------



// --------------------------------------------------------------------
// setter
// --------------------------------------------------------------------
MAGDYN_TEMPL void MAGDYN_INST::SetEpsilon(t_real eps, bool set_prec)
{
	m_eps = eps;
	if(set_prec)
		m_prec = static_cast<int>(std::abs(std::round(std::log10(m_eps))));
}


MAGDYN_TEMPL void MAGDYN_INST::SetPrecision(int prec, bool set_eps)
{
	m_prec = prec;
	if(set_eps)
		m_eps = std::pow(t_real(10.), -static_cast<t_real>(std::abs(m_prec)));
}


MAGDYN_TEMPL void MAGDYN_INST::SetUnitCellExtents(t_real uc_min, t_real uc_max)
{
	m_uc_min = uc_min;
	m_uc_max = uc_max;
}


MAGDYN_TEMPL void MAGDYN_INST::SetTemperature(t_real T)
{
	m_temperature = T;
}


MAGDYN_TEMPL void MAGDYN_INST::SetBoseCutoffEnergy(t_real E)
{
	m_bose_cutoff = E;
}


MAGDYN_TEMPL void MAGDYN_INST::SetUniteDegenerateEnergies(bool b)
{
	m_unite_degenerate_energies = b;
}


MAGDYN_TEMPL void MAGDYN_INST::SetForceIncommensurate(bool b)
{
	if(!m_ordering)
		m_ordering = tl2::zero<t_vec3_real>(3);
	m_force_incommensurate = b;
}


MAGDYN_TEMPL void MAGDYN_INST::SetPerformChecks(bool b)
{
	m_perform_checks = b;
}


MAGDYN_TEMPL void MAGDYN_INST::SetSilent(bool b)
{
	m_silent = b;
}


MAGDYN_TEMPL void MAGDYN_INST::SetPhaseSign(t_real sign)
{
	m_phase_sign = sign;
}


MAGDYN_TEMPL void MAGDYN_INST::SetCholeskyMaxTries(t_size max_tries)
{
	m_tries_chol = max_tries;
}


MAGDYN_TEMPL void MAGDYN_INST::SetCholeskyInc(t_real delta)
{
	m_delta_chol = delta;
}

MAGDYN_TEMPL void MAGDYN_INST::SetCholeskyFailOnWrong(bool fail)
{
	m_fail_wrong_chol = fail;
}



MAGDYN_TEMPL void MAGDYN_INST::SetMagneticFormFactor(const std::string& ffact, t_size idx)
{
	m_magffacts_version = increment_magffacts_version();

	if(idx >= m_magffacts.size())
		m_magffacts.resize(idx + 1);

	if(ffact == "")
	{
		m_magffacts[idx].clear();
		return;
	}

	// parse the given formula
	m_magffacts[idx] = GetExprParser();
	m_magffacts[idx].SetInvalid0(false);
	m_magffacts[idx].register_var("Q", 0.);
	m_magffacts[idx].register_var("Q2", 0.);
	m_magffacts[idx].register_var("s", 0.);
	m_magffacts[idx].register_var("s2", 0.);

	if(!m_magffacts[idx].parse_noexcept(ffact))
	{
		MAGDYN_CERR_OPT << "Magdyn error: Magnetic form factor formula #" << idx
			<< ": \"" << ffact << "\" could not be parsed."
			<< std::endl;
	}
}



MAGDYN_TEMPL void MAGDYN_INST::SetExternalField(const MAGDYN_TYPE::ExternalField& field)
{
	m_field = field;

	if(m_field.dir)
	{
		// normalise direction vector
		const t_real len = tl2::norm<t_vec3_real>(*m_field.dir);
		if(!tl2::equals_0<t_real>(len, m_eps))
			(*m_field.dir) /= len;
	}
}



/**
 * get the field in the lab coordinate system
 */
MAGDYN_TEMPL MAGDYN_INST::t_vec3_real MAGDYN_INST::GetExternalFieldLab(bool include_magnitude) const
{
	t_vec3_real field = tl2::zero<t_vec3_real>(3);

	bool use_field = !tl2::equals_0<t_real>(m_field.mag, m_eps) && m_field.dir;
	if(!use_field)
		return field;

	field = *m_field.dir;
	if(m_field.xtal_sys == SYS_REAL)
		field = m_xtalA * field;
	else if(m_field.xtal_sys == SYS_RECIP)
		field = m_xtalB * field;

	t_real field_len = tl2::norm<t_vec3_real>(field);
	if(!tl2::equals_0<t_real>(field_len, m_eps))
		field /= field_len;

	if(include_magnitude)
		field *= m_field.mag;

	return field;
}



MAGDYN_TEMPL void MAGDYN_INST::RotateExternalField(const t_vec3_real& axis, t_real angle)
{
	if(!m_field.dir)
		return;

	// TODO: case for fractional coordinates
	const t_mat33_real rot = tl2::rotation<t_mat33_real, t_vec3_real>(axis, angle, false);
	m_field.dir = rot * (*m_field.dir);
}



MAGDYN_TEMPL void MAGDYN_INST::RotateExternalField(t_real x, t_real y, t_real z, t_real angle)
{
	RotateExternalField(tl2::create<t_vec3_real>({ x, y, z }), angle);
}



/**
 * set the ordering wave vector (e.g., the helix pitch) for incommensurate structures
 */
MAGDYN_TEMPL void MAGDYN_INST::SetOrderingWavevector(const t_vec3_real& ordering)
{
	m_ordering = ordering;
	m_is_incommensurate = !tl2::equals_0<t_vec3_real>(*m_ordering, m_eps);
}



/**
 * set the rotation axis for the ordering wave vector
 */
MAGDYN_TEMPL void MAGDYN_INST::SetRotationAxis(const t_vec3_real& axis)
{
	m_rotaxis = axis;

	// normalise
	const t_real len = tl2::norm<t_vec3_real>(m_rotaxis);
	if(!tl2::equals_0<t_real>(len, m_eps))
		m_rotaxis /= len;
}



MAGDYN_TEMPL void MAGDYN_INST::SetCalcHamiltonian(bool H, bool Hp, bool Hm)
{
	m_calc_H  = H;
	m_calc_Hp = Hp;
	m_calc_Hm = Hm;
}



MAGDYN_TEMPL void MAGDYN_INST::SetCalcPolarisation(bool b)
{
	m_calc_pol  = b;
}



MAGDYN_TEMPL void MAGDYN_INST::AddVariable(MAGDYN_TYPE::Variable&& var)
{
	m_variables.emplace_back(std::forward<Variable&&>(var));
}



MAGDYN_TEMPL void MAGDYN_INST::SetVariable(MAGDYN_TYPE::Variable&& var)
{
	// is a variable with the same name already registered?
	auto iter = std::find_if(m_variables.begin(), m_variables.end(),
		[&var](const Variable& thevar)
	{
		return thevar.name == var.name;
	});

	if(iter == m_variables.end())
	{
		// add a new variable
		AddVariable(std::forward<Variable&&>(var));
	}
	else
	{
		// replace the value of an existing variable
		iter->value = var.value;
	}
}



MAGDYN_TEMPL void MAGDYN_INST::AddMagneticSite(MAGDYN_TYPE::MagneticSite&& site)
{
	m_sites.emplace_back(std::forward<MagneticSite&&>(site));
}



MAGDYN_TEMPL void MAGDYN_INST::SetMagneticSite(MAGDYN_TYPE::MagneticSite&& site)
{
	// is a site with the same name already registered?
	auto iter = std::find_if(m_sites.begin(), m_sites.end(),
		[&site](const MagneticSite& thesite)
	{
		return thesite.name == site.name;
	});

	if(iter == m_sites.end())
	{
		// add a new site
		AddMagneticSite(std::forward<MagneticSite&&>(site));
	}
	else
	{
		// replace the contents of an existing site
		*iter = site;
	}
}



MAGDYN_TEMPL void MAGDYN_INST::AddExchangeTerm(MAGDYN_TYPE::ExchangeTerm&& term)
{
	m_exchange_terms.emplace_back(std::forward<ExchangeTerm&&>(term));
}



MAGDYN_TEMPL void MAGDYN_INST::SetExchangeTerm(MAGDYN_TYPE::ExchangeTerm&& term)
{
	// is a term with the same name already registered?
	auto iter = std::find_if(m_exchange_terms.begin(), m_exchange_terms.end(),
		[&term](const ExchangeTerm& theterm)
	{
		return theterm.name == term.name;
	});

	if(iter == m_exchange_terms.end())
	{
		// add a new term
		AddExchangeTerm(std::forward<ExchangeTerm&&>(term));
	}
	else
	{
		// replace the contents of an existing term
		*iter = term;
	}
}



/**
 * calculate the B matrix from the crystal lattice
 */
MAGDYN_TEMPL
void MAGDYN_INST::SetCrystalLattice(t_real a, t_real b, t_real c,
	t_real alpha, t_real beta, t_real gamma)
{
	try
	{
		m_xtallattice[0] = a;
		m_xtallattice[1] = b;
		m_xtallattice[2] = c;

		m_xtalangles[0] = alpha;
		m_xtalangles[1] = beta;
		m_xtalangles[2] = gamma;

		// crystal fractional coordinate trafo matrices
		m_xtalA = tl2::A_matrix<t_mat33_real>(a, b, c, alpha, beta, gamma);
		m_xtalB = tl2::B_matrix<t_mat33_real>(a, b, c, alpha, beta, gamma);

		bool invA_ok = false;
		bool invB_ok = false;
		std::tie(m_xtalAinv, invA_ok) = tl2::inv(m_xtalA);
		std::tie(m_xtalBinv, invB_ok) = tl2::inv(m_xtalB);

		if(!invA_ok || !invB_ok)
		{
			MAGDYN_CERR_OPT << "Magdyn error: Crystal matrices are not invertible."
				<< std::endl;
		}
	}
	catch(const std::exception& ex)
	{
		m_xtalA = m_xtalAinv = tl2::unit<t_mat33_real>(3);
		m_xtalB = m_xtalBinv = tl2::unit<t_mat33_real>(3);

		MAGDYN_CERR_OPT << "Magdyn error: Could not calculate crystal matrices."
			<< std::endl;
	}
}



/**
 * calculate the UB matrix from the scattering plane and the crystal lattice
 * note: SetCrystalLattice() has to be called before this function
 */
MAGDYN_TEMPL
void MAGDYN_INST::SetScatteringPlane(t_real ah, t_real ak, t_real al,
	t_real bh, t_real bk, t_real bl)
{
	try
	{
		m_scatteringplane[0] = tl2::create<t_vec3_real>({ ah, ak, al });
		m_scatteringplane[1] = tl2::create<t_vec3_real>({ bh, bk, bl });
		m_scatteringplane[2] = tl2::cross(m_xtalB, m_scatteringplane[0], m_scatteringplane[1]);

		for(std::uint8_t i = 0; i < 3; ++i)
			m_scatteringplane[i] /= tl2::norm<t_vec3_real>(m_scatteringplane[i]);

		m_xtalUB = tl2::UB_matrix(m_xtalB,
			m_scatteringplane[0], m_scatteringplane[1], m_scatteringplane[2]);

		/*bool inv_ok = false;
		std::tie(m_xtalUBinv, inv_ok) = tl2::inv(m_xtalUB);

		if(!inv_ok)
		{
			MAGDYN_CERR_OPT << "Magdyn error: UB matrix is not invertible."
				<< std::endl;
		}*/
	}
	catch(const std::exception& ex)
	{
		m_xtalUB = /*m_xtalUBinv =*/ tl2::unit<t_mat33_real>(3);

		MAGDYN_CERR_OPT << "Magdyn error: Could not calculate scattering plane matrices."
			<< std::endl;
	}
}
// --------------------------------------------------------------------



// --------------------------------------------------------------------
/**
 * get an expression parser object with registered variables
 */
MAGDYN_TEMPL
tl2::ExprParser<t_cplx> MAGDYN_INST::GetExprParser() const
{
	tl2::ExprParser<t_cplx> parser;

	// register all variables
	parser.SetAutoregisterVariables(false);
	for(const Variable& var : m_variables)
		parser.register_var(var.name, var.value);

	return parser;
}
// --------------------------------------------------------------------


#endif
