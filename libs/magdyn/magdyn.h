/**
 * magnetic dynamics
 * @author Tobias Weber <tweber@ill.fr>
 * @date 2022 - 2026
 * @license GPLv3, see 'LICENSE' file
 *
 * References:
 *   - (Toth 2015) S. Toth and B. Lake, J. Phys.: Condens. Matter 27 166002 (2015):
 *                 https://doi.org/10.1088/0953-8984/27/16/166002
 *                 https://arxiv.org/abs/1402.6069
 *   - (McClarty 2022) https://doi.org/10.1146/annurev-conmatphys-031620-104715
 *   - (Heinsdorf 2021) N. Heinsdorf, manual example calculation for a simple
 *                      ferromagnetic case, personal communications, 2021/2022.
 *
 * @desc The magdyn library implements the formalism given by (Toth 2015).
 * @desc For further references, see the 'LITERATURE' file.
 *
 * Note that in the code "exchange terms" and "couplings" are use synonymously,
 * as are "magnetic sites" and "atoms".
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

#ifndef __MAGDYN_DECL_H__
#define __MAGDYN_DECL_H__

#include <vector>
#include <array>
#include <tuple>
#include <unordered_set>
#include <unordered_map>
#include <functional>
#include <string>
#include <string_view>
#include <iostream>
#include <iomanip>

#include <boost/container_hash/hash.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/histogram.hpp>

#include "tlibs2/libs/maths.h"
#include "tlibs2/libs/expr.h"

#include "structs.h"
#include "helpers.h"



#ifndef SWIG  // TODO: remove this as soon as swig understands concepts

#define MAGDYN_TEMPL                                        \
	template<                                               \
		class t_mat, class t_vec,                           \
		class t_cplx, class t_real, class t_size,           \
		template<class, std::size_t, std::size_t> class t_mat_static,  \
		template<class, std::size_t> class t_vec_static>    \
	requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> &&    \
		tl2::is_mat<t_mat_static<t_real, 3, 3>> &&          \
		tl2::is_vec<t_vec_static<t_real, 3>>

#define MAGDYN_INST                                       \
	magdyn::MagDyn<t_mat, t_vec, t_cplx, t_real,          \
	t_size, t_mat_static, t_vec_static>

#else  // SWIG
#define MAGDYN_TEMPL                                      \
	template<                                             \
		class t_mat, class t_vec,                         \
		class t_cplx, class t_real, class t_size>

#define MAGDYN_INST                                       \
	magdyn::MagDyn<t_mat, t_vec, t_cplx, t_real, t_size>

#endif  // SWIG

#define MAGDYN_TYPE typename MAGDYN_INST

//#define MAGDYN_COMPAT


// only print if it's not set to silent mode
#define MAGDYN_CERR_OPT if(!m_silent) std::cerr


namespace magdyn {


/**
 * calculates magnon dynamics,
 * implementing the formalism given in (Toth 2015)
 */
template<
	class t_mat, class t_vec,
	class t_cplx = typename t_mat::value_type,
	class t_real = double,
	class t_size = std::size_t
#ifndef SWIG  // TODO: remove this as soon as swig understands template templates
	,
	template<class, std::size_t, std::size_t> class t_mat_static = tl2::mat_static,
	template<class, std::size_t> class t_vec_static = tl2::vec_static
#endif
>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
	requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec> &&
		tl2::is_mat<t_mat_static<t_real, 3, 3>> && tl2::is_vec<t_vec_static<t_real, 3>>
#endif
class MagDyn
{
public:
	// --------------------------------------------------------------------
	// structs and types
	// --------------------------------------------------------------------
#ifndef SWIG  // TODO: remove this as soon as swig understands template templates
	using t_vec4 = t_vec_static<t_cplx, 4>;
	using t_mat44 = t_mat_static<t_cplx, 4, 4>;
	using t_vec4_real = t_vec_static<t_real, 4>;
	using t_mat44_real = t_mat_static<t_real, 4, 4>;

	using t_vec3 = t_vec_static<t_cplx, 3>;
	using t_mat33 = t_mat_static<t_cplx, 3, 3>;
	using t_vec3_real = t_vec_static<t_real, 3>;
	using t_mat33_real = t_mat_static<t_real, 3, 3>;
#else  // SWIG
	using t_vec4 = tl2::vec_static<t_cplx, 4>;
	using t_mat44 = tl2::mat_static<t_cplx, 4, 4>;
	using t_vec4_real = tl2::vec_static<t_real, 4>;
	using t_mat44_real = tl2::mat_static<t_real, 4, 4>;

	using t_vec3 = tl2::vec_static<t_cplx, 3>;
	using t_mat33 = tl2::mat_static<t_cplx, 3, 3>;
	using t_vec3_real = tl2::vec_static<t_real, 3>;
	using t_mat33_real = tl2::mat_static<t_real, 3, 3>;
#endif

	// shadow template parameters
	using t_real_ = t_real;
	using t_cplx_ = t_cplx;
	using t_size_ = t_size;
	using t_mat_ = t_mat;
	using t_vec_ = t_vec;

	using MagneticSite = t_MagneticSite<t_mat33, t_vec3, t_vec3_real, t_size, t_real>;
	using MagneticSites = std::vector<MagneticSite>;

	using ExchangeTerm = t_ExchangeTerm<t_mat33, t_vec3, t_vec3_real, t_size, t_cplx, t_real>;
	using ExchangeTerms = std::vector<ExchangeTerm>;

	using Variable = t_Variable<t_cplx>;
	using Variables = std::vector<Variable>;

	using ExternalField = t_ExternalField<t_vec3_real, t_real>;

	using EnergyAndWeight = t_EnergyAndWeight<t_mat33, t_vec, t_real, t_size, t_cplx>;
	using EnergiesAndWeights = std::vector<EnergyAndWeight>;

	using SofQE = t_SofQE<t_mat, t_vec, t_real, t_size, t_cplx, t_vec3_real, t_mat33>;
	using SofQEs = std::vector<SofQE>;

	using t_indices = std::pair<t_size, t_size>;
	using t_Jmap = std::unordered_map<t_indices, t_mat33, boost::hash<t_indices>>;

	// histogram type
	using t_histo = boost::histogram::histogram<
		std::tuple<boost::histogram::axis::regular<t_real,
			boost::use_default, boost::use_default, boost::use_default>>>;
	// --------------------------------------------------------------------



public:
	MagDyn() = default;
	~MagDyn() = default;

	MagDyn(const MagDyn&) = default;
	MagDyn& operator=(const MagDyn&) = default;


	// --------------------------------------------------------------------
	// cleanup functions
	// --------------------------------------------------------------------
	// clear all
	void Clear();

	// clear all parser variables
	void ClearVariables();
	void ClearMagneticSites();
	void ClearExchangeTerms();
	void ClearExternalField();
	void ClearMagneticFormFactors();
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// getter
	// --------------------------------------------------------------------
	t_real GetEpsilon() const;
	int GetPrecision() const;
	std::pair<t_real, t_real> GetUnitCellExtents() const;

	const Variables& GetVariables() const;
	const MagneticSites& GetMagneticSites() const;
	MagneticSites& GetMagneticSites();
	t_size GetMagneticSitesCount(bool dont_count_equivalent = false, bool ignore_symidx0 = false) const;
	const ExchangeTerms& GetExchangeTerms() const;
	ExchangeTerms& GetExchangeTerms();
	t_size GetExchangeTermsCount(bool dont_count_equivalent = false) const;
	t_size GetExpectedBandsCount(bool only_creation = false) const;

	const ExternalField& GetExternalField() const;
	const t_vec3_real& GetRotationAxis() const;
	const t_vec3_real& GetOrderingWavevector() const;
	std::array<bool, 3> GetCalcHamiltonian() const;

	t_real GetTemperature() const;
	t_real GetBoseCutoffEnergy() const;

	const std::string& GetMagneticFormFactor(t_size idx = 0) const;
	t_size GetMagneticFormFactorCount() const;

	const t_mat33_real& GetCrystalATrafo(bool inv = false) const;
	const t_mat33_real& GetCrystalBTrafo(bool inv = false) const;
	const t_mat33_real& GetCrystalUBTrafo() const;

	const MagneticSite& GetMagneticSite(t_size idx) const;
	MagneticSite& GetMagneticSite(t_size idx);
	const ExchangeTerm& GetExchangeTerm(t_size idx) const;
	ExchangeTerm& GetExchangeTerm(t_size idx);

	bool IsIncommensurate() const;
	bool GetPerformChecks() const;
	bool GetSilent() const;

	t_real GetPhaseSign() const;

	// get number of magnetic sites with the given name (to check if the name is unique)
	std::vector<const MagneticSite*> FindMagneticSites(const std::string& name) const;

	// get magnetic site with the given name
	const MagneticSite* FindMagneticSite(const std::string& name) const;

	// get the index of a magnetic site from its name
	t_size GetMagneticSiteIndex(const std::string& name) const;

	// get the index of an exchange term from its name
	t_size GetExchangeTermIndex(const std::string& name) const;

	std::vector<t_vec3_real> GetMagneticSitePositions() const;
	std::vector<t_vec4_real> GetMagneticSitePositionsHom() const;

	std::vector<t_real> GetCrystalLattice() const;
	const t_vec3_real* GetScatteringPlane() const;

	// get the needed supercell ranges from the exchange terms
	std::tuple<t_vec3_real, t_vec3_real> GetSupercellMinMax() const;

	// local basis for the site spins
	t_mat GetSiteTrafo(bool include_z = true) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// setter
	// --------------------------------------------------------------------
	void SetEpsilon(t_real eps, bool set_prec = true);
	void SetPrecision(int prec, bool set_eps = true);
	void SetUnitCellExtents(t_real uc_min, t_real uc_max);

	void SetTemperature(t_real T);
	void SetBoseCutoffEnergy(t_real E);
	void SetUniteDegenerateEnergies(bool b);
	void SetForceIncommensurate(bool b);
	void SetPerformChecks(bool b);
	void SetSilent(bool b);

	void SetPhaseSign(t_real sign);
	void SetCholeskyMaxTries(t_size max_tries);
	void SetCholeskyInc(t_real delta);
	void SetCholeskyFailOnWrong(bool fail);

	void SetMagneticFormFactor(const std::string& ffact, t_size idx = 0);

	void SetExternalField(const ExternalField& field);
	void RotateExternalField(const t_vec3_real& axis, t_real angle);
	void RotateExternalField(t_real x, t_real y, t_real z, t_real angle);

	// set the ordering wave vector (e.g., the helix pitch) for incommensurate structures
	void SetOrderingWavevector(const t_vec3_real& ordering);
	std::optional<t_size> GetFullOrderingRotation(t_size max_times = 2) const;

	// set the rotation axis for the ordering wave vector
	void SetRotationAxis(const t_vec3_real& axis);

	void SetCalcHamiltonian(bool H, bool Hp, bool Hm);
	void SetCalcPolarisation(bool);

	void AddVariable(Variable&& var);
	void SetVariable(Variable&& var);

	void AddMagneticSite(MagneticSite&& site);
	void SetMagneticSite(MagneticSite&& site);

	void AddExchangeTerm(ExchangeTerm&& term);
	void SetExchangeTerm(ExchangeTerm&& term);

	// calculate the B matrix from the crystal lattice
	void SetCrystalLattice(t_real a, t_real b, t_real c,
		t_real alpha, t_real beta, t_real gamma);

	// calculate the UB matrix from the scattering plane and the crystal lattice
	// note: SetCrystalLattice() has to be called before this function
	void SetScatteringPlane(t_real ah, t_real ak, t_real al,
		t_real bh, t_real bk, t_real bl);
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// helper functions
	// --------------------------------------------------------------------
	t_vec3_real RotateQ(const t_vec3_real& Q, const t_vec3_real& axis, t_real angle) const;
	std::array<t_real, 3> RotateQ(t_real h, t_real k, t_real l,
		t_real axis_h, t_real axis_k, t_real axis_l, t_real angle) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// get an expression parser object with registered variables
	tl2::ExprParser<t_cplx> GetExprParser() const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// sanity checks
	// --------------------------------------------------------------------
	// check if the site index is valid
	bool CheckMagneticSite(t_size idx, bool print_error = true) const;

	// check if the term index is valid
	bool CheckExchangeTerm(t_size idx, bool print_error = true) const;

	// check if imaginary weights remain
	bool CheckImagWeights(const SofQE& S) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// symmetrisation and generation functions
	// --------------------------------------------------------------------
	// generate symmetric positions based on the given symops
	void SymmetriseMagneticSites(const std::vector<t_mat44_real>& symops);

	// generate symmetric exchange terms based on the given symops
	void SymmetriseExchangeTerms(const std::vector<t_mat44_real>& symops);

	// generate possible couplings up to a certain distance
	void GeneratePossibleExchangeTerms(
		t_real dist_max, t_size _sc_max,
		std::optional<t_size> couplings_max);

	// extend the magnetic structure
	void ExtendStructure(t_size x_size, t_size y_size, t_size z_size,
		bool remove_duplicates = true, bool flip_spin = false);

	// modify exchange term whose sites point to sc positions that are also available in the uc
	void FixExchangeTerms(t_size x_size = 1, t_size y_size = 1, t_size z_size = 1);

	// remove literal duplicate sites (not symmetry-equivalent ones)
	void RemoveDuplicateMagneticSites();

	// remove literal duplicate couplings (not symmetry-equivalent ones)
	void RemoveDuplicateExchangeTerms();

	// are two sites equivalent with respect to the given symmetry operators?
	bool IsSymmetryEquivalent(const MagneticSite& site1, const MagneticSite& site2,
		const std::vector<t_mat44_real>& symops) const;

	// are two couplings equivalent with respect to the given symmetry operators?
	bool IsSymmetryEquivalent(const ExchangeTerm& term1, const ExchangeTerm& term2,
		const std::vector<t_mat44_real>& symops) const;

	// assign symmetry group indices to sites and couplings
	void CalcSymmetryIndices(const std::vector<t_mat44_real>& symops);

	// assign exchange constants to all couplings with the same symmetry index
	t_size AssignCouplingsBySymmetryIndex(t_size symmidx,
		const std::string* J, const std::string* DMI = nullptr, const std::string* Js = nullptr);

	// sort couplings by their lengths
	void SortExchangeTerms();

	// remove sites that don't have any coupling
	void RemoveUnusedMagneticSites();

	// remove terms that don't have a coupling constant
	void RemoveUnusedExchangeTerms();
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// calculation functions
	// --------------------------------------------------------------------
	// (re)calculate the entire magnetic structure
	void CalcMagneticStructure();

	// calculate the rotation matrix for the external field
	void CalcExternalField();
	t_vec3_real GetExternalFieldLab(bool include_magnitude = true) const;

	// calculate the spin rotation trafo for the magnetic sites
	// and parse any given expressions
	void CalcMagneticSite(MagneticSite& site, bool calc_spin_dir = true);
	void CalcMagneticSite(t_size idx);

	// calculate the spin rotation trafo for the magnetic sites
	// and parse any given expressions
	void CalcMagneticSites();

	// parse the exchange term expressions and calculate all properties
	void CalcExchangeTerm(ExchangeTerm& term);

	// parse all exchange term expressions and calculate all properties
	void CalcExchangeTerms();

	// calculate the real-space interaction matrix J of
	// equations (10) - (13) from (Toth 2015)
	t_mat33 CalcRealJ(const ExchangeTerm& term) const;

	// calculate the reciprocal interaction matrices J(Q) and J(-Q) of
	// equations (12) and (14) from (Toth 2015)
	t_Jmap CalcReciprocalJs() const;
	t_Jmap CalcReciprocalJs(const t_vec3_real& Qvec) const;

	// sort eigenstates by their energies
	void SortByEnergies(SofQE& S) const;

	// get energy term for external field
	t_cplx CalcFieldEnergy(t_size site_idx) const;

	// get the hamiltonian at the given momentum
	// @note implements the formalism given by (Toth 2015)
	// @note a first version for a simplified ferromagnetic dispersion was based on (Heinsdorf 2021)
	t_mat CalcHamiltonian(const t_vec3_real& Qvec) const;

	// get the differentiated hamiltonian, ∂H/∂Q, at the given momentum Q
	// @note implements the formalism given by (Toth 2015)
	t_mat CalcHamiltonianDiff(const t_vec3_real& Qvec, const t_vec3_real& dQ,
		bool use_site_phases = false, const t_vec3_real* Qvec_central = nullptr) const;

	// get the energies from a hamiltonian
	// @note implements the formalism given by (Toth 2015)
	SofQE CalcEnergiesFromHamiltonian(
		const t_mat& _H, const t_vec3_real& Qvec, bool only_energies = false,
		const t_vec3_real* Qvec_central = nullptr /* for incommensurate case */) const;

	// get the dynamical structure factor from a hamiltonian
	// @note implements the formalism given by (Toth 2015)
	bool CalcCorrelationsFromHamiltonian(SofQE& S) const;

	// calculate orthogonal projector for magnetic neutron scattering,
	// see (Shirane 2002), p. 37, equation (2.64)
	t_mat33 CalcOrthoProjector(const t_vec3_real& Q, bool Q_in_invA = true) const;

	// applies projectors, form and weight factors to get neutron intensities
	// @note implements the formalism given by (Toth 2015)
	void CalcIntensities(SofQE& S) const;

	// calculates the polarisation matrix
	bool CalcPolarisation(const t_vec3_real& Q_rlu, EnergyAndWeight& E_and_S) const;

	// unite degenerate energies and their corresponding eigenstates
	SofQE UniteEnergies(const SofQE& S) const;

	// get the energies and the spin-correlation at the given momentum
	// (also calculates incommensurate contributions and applies weight factors)
	// @note implements the formalism given by (Toth 2015)
	SofQE CalcEnergies(const t_vec3_real& Q_rlu, bool only_energies = false) const;

	EnergiesAndWeights CalcEnergies(t_real h, t_real k, t_real l,
		bool only_energies = false) const;

	// generates the dispersion along the given Q path
	SofQEs CalcDispersion(t_real h_start, t_real k_start, t_real l_start,
		t_real h_end, t_real k_end, t_real l_end,
		t_size num_Qs = 128, t_size num_threads = 4,
		bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		std::function<void(const SofQE*)> *result_fkt = nullptr) const;

	// generates the dispersion for the given Q points
	SofQEs CalcDispersion(const std::vector<t_vec3_real>& Qs,
		t_size num_threads = 4, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		std::function<void(const SofQE*)> *result_fkt = nullptr) const;

	// generates the dispersion along the given 2d Q surface
	SofQEs CalcDispersion(t_real h_start, t_real k_start, t_real l_start,
		t_real h_end1, t_real k_end1, t_real l_end1,
		t_real h_end2, t_real k_end2, t_real l_end2,
		t_size num_Qs_sqrt = 128, t_size num_threads = 4,
		bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		std::function<void(const SofQE*)> *result_fkt = nullptr) const;

	// get the energy minimum at Q = (000)
	// @note a first version for a simplified ferromagnetic dispersion was based on (Heinsdorf 2021)
	t_real CalcMinimumEnergyQ0() const;

	// get the ground-state energy
	// @note zero-operator term in expansion of equation (20) in (Toth 2015)
	t_real CalcGroundStateEnergy() const;

	// minimise energy to found ground state
	bool CalcGroundState(const std::unordered_set<std::string>* fixed_params = nullptr,
		bool verbose = false, const std::atomic<bool> *stop_request = nullptr);

	bool CalcGroundStateUniqueSymmetry(const std::unordered_set<std::string>* fixed_params = nullptr,
		bool verbose = false, const std::atomic<bool> *stop_request = nullptr);
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// topological calculations
	// --------------------------------------------------------------------
	std::tuple<std::vector<t_vec>, SofQE> CalcBerryConnections(
	  const t_vec3_real& Q_start, t_real delta = 1e-6,
	  const std::vector<t_size>* perm = nullptr) const;

	std::tuple<t_vec, SofQE, t_vec /*chern_partial*/> CalcBerryCurvatures(
	  const t_vec3_real& Q_start, const t_vec3_real& Q_step1, const t_vec3_real& Q_step2,
		const std::vector<t_size>* perm = nullptr, int calc_method = -1) const;

	t_vec CalcChernNumbers(
		const t_vec3_real& Q_start, const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2,
		t_size Q_grid_x = 64, t_size Q_grid_y = 64, std::vector<t_size> *groups = nullptr,
		t_size num_threads = 0 /* automatic */, int calc_method = -1) const;

	std::vector<t_real> CalcThermalHallConductivity(
		const t_vec3_real& Q_start, const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2,
		t_size Q_grid_x = 64, t_size Q_grid_y = 64, const std::vector<t_real>& Ts = { 10. },
		t_size num_threads = 0 /* automatic */) const;

	std::vector<t_vec3_real> CalcThermalHallConductivity3d(const t_vec3_real& Q_start,
		const t_vec3_real& Q_dir1, const t_vec3_real& Q_dir2, const t_vec3_real& Q_dir3,
		t_size Q_grid_x = 32, t_size Q_grid_y = 32, t_size Q_grid_z = 32,
		const std::vector<t_real>& Ts = { 10. }, t_size num_threads = 0 /* automatic */) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// differentiation / group velocity calculations
	// --------------------------------------------------------------------
	std::tuple<std::vector<t_real>, SofQE> CalcGroupVelocities(const t_vec3_real& Q,
		const t_vec3_real& deltaQ, const std::vector<t_size>* perm = nullptr) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// powder calculation
	// --------------------------------------------------------------------
	// generates the powder energies for the given Q point
	SofQEs CalcPowder(t_real Q_invA,
		t_size num_points = 4096, t_size num_threads = 4, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		std::function<void(const SofQE*)> *result_fkt = nullptr) const;

	// generates the powder energies for the given Q point, binning the energies
	t_histo CalcPowderBin(t_real Q_invA,
		t_real E_start = 0., t_real E_end = 5., t_size E_num = 128,
		t_size num_points = 4096, t_size num_threads = 4,
		bool calc_weights = true, bool ortho_proj = true,
		std::function<bool(int, int)> *progress_fkt = nullptr) const;
	// --------------------------------------------------------------------


	// --------------------------------------------------------------------
	// loading and saving
	// --------------------------------------------------------------------
	// generates the dispersion plot along the given Q path
	bool SaveDispersion(const std::string& filename,
		t_real h_start, t_real k_start, t_real l_start,
		t_real h_end, t_real k_end, t_real l_end,
		t_size num_Qs = 128, t_size num_threads = 4,
		bool as_py = false, bool as_binary = false, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr) const;

	// generates the dispersion plot along the given Q path
	bool SaveDispersion(std::ostream& ostr,
		t_real h_start, t_real k_start, t_real l_start,
		t_real h_end, t_real k_end, t_real l_end,
		t_size num_Qs = 128, t_size num_threads = 4,
		bool as_py = false, bool as_binary = false, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		bool write_header = true) const;

	// generates the dispersion plot for the given Q values
	bool SaveDispersion(std::ostream& ostr,
		const std::vector<t_vec3_real>& Qs,
		t_size num_threads = 4,
		bool as_py = false, bool as_binary = false, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		bool write_header = true) const;

	// generates the dispersion plot along multiple Q paths
	bool SaveMultiDispersion(const std::string& filename,
		const std::vector<t_vec3_real>& Qs,
		t_size num_Qs = 128, t_size num_threads = 4,
		bool as_py = false, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		const std::vector<std::string>* Q_names = nullptr) const;

	// generates the dispersion plot along multiple Q paths
	bool SaveMultiDispersion(std::ostream& ostr,
		const std::vector<t_vec3_real>& Qs,
		t_size num_Qs = 128, t_size num_threads = 4,
		bool as_py = false, bool calc_weights = true,
		std::function<bool(int, int)> *progress_fkt = nullptr,
		const std::vector<std::string>* Q_names = nullptr) const;

	// load a configuration from a file
	bool Load(const std::string& filename);

	// save the configuration to a file
	bool Save(const std::string& filename) const;

	// load a configuration from a property tree
	bool Load(const boost::property_tree::ptree& node);

	// save the configuration to a property tree
	bool Save(boost::property_tree::ptree& node) const;
	// --------------------------------------------------------------------


protected:
	// converts the rotation matrix rotating the local spins to ferromagnetic
	// [001] directions into the vectors comprised of the matrix columns
	// @see equation (9) and (51) from (Toth 2015)
	std::tuple<t_vec3, t_vec3> rot_to_trafo(const t_mat33& R);

	// rotate local spin to ferromagnetic [001] direction
	// @see equations (7) and (9) from (Toth 2015)
	std::tuple<t_vec3, t_vec3> spin_to_trafo(const t_vec3_real& spin_dir);


private:
	// magnetic sites
	MagneticSites m_sites{};

	// magnetic couplings
	ExchangeTerms m_exchange_terms{};

	// open variables in expressions
	Variables m_variables{};

	// external field
	ExternalField m_field{};
	// matrix to rotate field into the [001] direction
	t_mat33 m_rot_field{ tl2::unit<t_mat33>(3) };
	// matrix to rotate inverted field into the [001] direction
	t_mat33 m_rot_negfield{ tl2::unit<t_mat33>(3) };

	// ordering wave vector for incommensurate helical structures
	std::optional<t_vec3_real> m_ordering{ std::nullopt };

	// helix rotation axis for incommensurate structures
	t_vec3_real m_rotaxis{ tl2::create<t_vec3_real>({ 1., 0., 0. }) };

	// Q-independent part of the reciprocal J factors
	t_Jmap m_J_Q0{};
	bool m_J_Q0_valid { false };

	// calculate the hamiltonian for Q, Q+ordering, and Q-ordering
	bool m_calc_H{ true };
	bool m_calc_Hp{ true };
	bool m_calc_Hm{ true };

	// calculate a rotated S for polarisation analysis
	bool m_calc_pol{ false };

	// direction to rotation spins into, usually [001]
	t_vec3_real m_zdir{ tl2::create<t_vec3_real>({ 0., 0., 1. }) };

	// temperature (-1: disable bose factor)
	t_real m_temperature{ -1. };

	// bose cutoff energy to avoid infinities
	t_real m_bose_cutoff{ 0.025 };

	// formulas for the magnetic form factors
	std::vector<tl2::ExprParser<t_cplx>> m_magffacts{};
	t_size m_magffacts_version { increment_magffacts_version() };

	// crystal lattice
	t_real m_xtallattice[3]{ 5., 5., 5. };
	t_real m_xtalangles[3]
	{
		t_real(0.5) * tl2::pi<t_real>,
		t_real(0.5) * tl2::pi<t_real>,
		t_real(0.5) * tl2::pi<t_real>
	};
	t_mat33_real m_xtalA{ tl2::unit<t_mat33_real>(3) };
	t_mat33_real m_xtalB{ tl2::unit<t_mat33_real>(3) };
	t_mat33_real m_xtalUB{ tl2::unit<t_mat33_real>(3) };
	t_mat33_real m_xtalAinv{ tl2::unit<t_mat33_real>(3) };
	t_mat33_real m_xtalBinv{ tl2::unit<t_mat33_real>(3) };
	//t_mat33_real m_xtalUBinv{ tl2::unit<t_mat33_real>(3) };

	//scattering plane
	t_vec3_real m_scatteringplane[3]
	{
		tl2::create<t_vec3_real>({ 1., 0., 0. }),  // in-plane, x
		tl2::create<t_vec3_real>({ 0., 1., 0. }),  // in-plane, y
		tl2::create<t_vec3_real>({ 0., 0., 1. }),  // out-of-plane, z
	};

	t_real m_uc_min{ -0.5 };                    //
	t_real m_uc_max{ +0.5 };                    // unit cell extents

	// settings
	bool m_is_incommensurate{ false };
	bool m_force_incommensurate{ false };
	bool m_unite_degenerate_energies{ true };
	bool m_perform_checks{ false };
	bool m_silent { false };

	// precisions
	t_real m_eps{ std::is_same_v<t_real, float> ? 1e-4 : 1e-6 };
	int m_prec{ std::is_same_v<t_real, float> ? 4 : 6 };

	// settings for cholesky decomposition
	t_size m_tries_chol{ 50 };
	t_real m_delta_chol{ m_eps };
	bool m_fail_wrong_chol { true };            // return on cholesky failure

	// conventions
	t_real m_phase_sign{ -1. };

	// constants
	static constexpr const t_cplx s_imag { t_real(0), t_real(1) };
	static constexpr const std::array<std::string_view, 3> g_comp_names{{ "x", "y", "z" }};

	static t_size increment_magffacts_version()
	{
		static std::atomic<t_size> version{};
		return ++version;
	}
};

}
#endif
