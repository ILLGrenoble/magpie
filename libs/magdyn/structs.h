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
 *
 * @desc The magdyn library implements the formalism given by (Toth 2015).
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

#ifndef __MAGDYN_STRUCTS_H__
#define __MAGDYN_STRUCTS_H__


#include "tlibs2/libs/maths.h"

#include "magdyn.h"


namespace magdyn {

// ----------------------------------------------------------------------------
// input- and output struct templates
// ----------------------------------------------------------------------------

// string array types
using t_strarr3 = std::array<std::string, 3>;
using t_strarr33 = std::array<std::array<std::string, 3>, 3>;



enum CoordSys
{
	SYS_LAB   = 0,  // orthogonal lab system
	SYS_REAL  = 1,  // fractional crystal coordinates
	SYS_RECIP = 2,  // reciprocal lattice units
};



/**
 * magnetic sites
 */
template<class t_mat33, class t_vec3, class t_vec3_real,
	class t_size = std::size_t,
	class t_real = typename t_vec3_real::value_type>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat33> && tl2::is_vec<t_vec3_real> && tl2::is_vec<t_vec3>
#endif
struct t_MagneticSite
{
	// ------------------------------------------------------------------------
	// input properties
	std::string name{};          // identifier
	t_size sym_idx{};            // groups positions belonging to the same symmetry group (0: none)
	std::optional<t_size> ffact_idx{};  // which of the given form factors to use?

	t_strarr3 pos{};             // magnetic site position

	t_strarr3 spin_dir{};        // spin direction
	t_strarr3 spin_ortho{};      // spin orthogonal vector

	std::string spin_mag{};      // spin magnitude
	std::optional<t_mat33> g_e{};  // electron g factor
	bool xtal_sys{ false };      // spin direction in fractional units?
	// ------------------------------------------------------------------------

	// ------------------------------------------------------------------------
	// calculated properties
	t_vec3_real pos_calc{};      // magnetic site position

	t_vec3_real spin_dir_calc{}; // spin vector
	t_vec3 trafo_z_calc{};       // trafo z vector (3rd column in trafo matrix)
	t_vec3 trafo_plane_calc{};   // trafo orthogonal plane (1st and 2nd columns)
	t_vec3 trafo_plane_conj_calc{};

	t_vec3 ge_trafo_z_calc{};    // g_e * trafo z vector
	t_vec3 ge_trafo_plane_calc{};// g_e * trafo orthogonal plane
	t_vec3 ge_trafo_plane_conj_calc{};

	t_real spin_mag_calc{};      // spin magnitude
	// ------------------------------------------------------------------------
};



/**
 * couplings between magnetic sites
 */
template<class t_mat33, class t_vec3, class t_vec3_real,
	class t_size = std::size_t,
	class t_cplx = typename t_mat33::value_type,
	class t_real = typename t_vec3_real::value_type>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat33> && tl2::is_vec<t_vec3>
#endif
struct t_ExchangeTerm
{
	// ------------------------------------------------------------------------
	// input properties (parsable expressions)
	std::string name{};          // identifier
	t_size sym_idx{};            // groups couplings belonging to the same symmetry group (0: none)

	std::string site1{};         // name of first magnetic site
	std::string site2{};         // name of second magnetic site
	t_strarr3 dist{};            // distance between unit cells

	std::string J{};             // Heisenberg interaction
	t_strarr3 dmi{};             // Dzyaloshinskij-Moriya interaction
	t_strarr33 Jgen{};           // general exchange interaction
	// ------------------------------------------------------------------------

	// ------------------------------------------------------------------------
	// calculated properties
	t_size site1_calc{};         // index of first magnetic site
	t_size site2_calc{};         // index of second magnetic site
	t_vec3_real dist_calc{};     // distance between unit cells
	t_real length_calc{};        // length of the coupling (in lab units)

	t_cplx J_calc{};             // Heisenberg interaction
	std::optional<t_vec3> dmi_calc{};    // Dzyaloshinskij-Moriya interaction
	std::optional<t_mat33> Jgen_calc{};  // general exchange interaction

	t_mat33 J_real{};            // real-space J factors
	// ------------------------------------------------------------------------
};



/**
 * terms related to an external magnetic field
 */
template<class t_vec3_real, class t_real>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_vec<t_vec3_real>
#endif
struct t_ExternalField
{
	std::optional<t_vec3_real> dir{};  // field direction
	int xtal_sys{ SYS_LAB };     // field direction in fractional units?
	t_real mag{};                // field magnitude

	bool align_spins{};          // align spins along external field
	bool keep_spin_signs{};      // keep the senses of the spins

	bool align_ordering{};       // align ordering vector along external field
};



/**
 * eigenenergies and spin-spin correlation matrix
 */
template<class t_mat33, class t_vec, class t_real,
	class t_size = std::size_t,
	class t_cplx = typename t_mat33::value_type>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat33>
#endif
struct t_EnergyAndWeight
{
	t_real E{};                  // eigenenergy of hamiltonian
	t_vec state{};               // eigenstate of hamiltonian
	t_vec state_comm{};          // eigenstate of hamiltonian after commutator correction

	t_mat33 S{};                 // full dynamical structure factor
	t_cplx S_sum{};
	t_real weight_full{};

	t_mat33 S_perp{};            // projected dynamical structure factor for neutron scattering
	t_cplx S_perp_sum{};
	t_real weight_perp{};
#ifdef MAGDYN_COMPAT
	t_real weight{};             // synonym for weight_perp
#endif

	t_mat33 S_pol{};             // full dynamical structure factor
	t_cplx S_pol_sum{};
	t_real weight_pol_full{};

	t_mat33 S_pol_perp{};        // projected dynamical structure factor for neutron scattering
	t_cplx S_pol_perp_sum{};
	t_real weight_pol_perp{};

	t_size degeneracy{1};        // degeneracy counter
	int ordering_sign{0};        // incommensurate branch sign, (-1, 0, 1)
};



/**
 * energies and correlations
 */
template<class t_mat, class t_vec,
	class t_real = double,
	class t_size = std::size_t,
	class t_cplx = typename t_mat::value_type,
	class t_vec3_real = tl2::vec_static<t_real, 3>,
	class t_mat33 = tl2::mat_static<t_cplx, 3, 3>>
#ifndef SWIG  // TODO: remove this as soon as swig understands concepts
requires tl2::is_mat<t_mat> && tl2::is_vec<t_vec3_real> && tl2::is_mat<t_mat33>
#endif
struct t_SofQE
{
	t_vec3_real Q_rlu{};         // momentum transfer in rlu
	t_vec3_real Q_invA{};        // momentum transfer in A^(-1)
	t_vec3_real Q_central_rlu{}; // central momentum transfer in rlu, for incommensurate structures
	t_vec3_real Q_central_invA{};// central momentum transfer in A^(-1), for incommensurate structures
	//t_mat comm{};                // commutators

	t_mat H{};                   // hamiltonian
	t_mat H_triag{};             // triangulised hamiltonian after cholesky decomposition
	t_mat H_comm{};              // final hamiltonian with correct commutators
	t_mat evec_mat{};            // eigenvector matrix for H
	t_mat evec_mat_comm{};       // eigenvector matrix for H with correct commutators

	// ------------------------------------------------------------------------
	// incommensurate case
	t_mat H_p{};                 // additional hamiltonian for the incommensurate case Q+O
	t_mat H_triag_p{};           // ... after cholesky decomposition
	t_mat H_comm_p{};            // ... and with correct commutators
	t_mat evec_mat_p{};          // eigenvector matrix for H_p
	t_mat evec_mat_comm_p{};     // eigenvector matrix for H_p with correct commutators

	t_mat H_m{};                 // additional hamiltonian for the incommensurate case Q-O
	t_mat H_triag_m{};           // ... after cholesky decomposition
	t_mat H_comm_m{};            // ... and with correct commutators
	t_mat evec_mat_m{};          // eigenvector matrix for H_m
	t_mat evec_mat_comm_m{};     // eigenvector matrix for H_m with correct commutators
	// ------------------------------------------------------------------------

	// energies and correlations
	std::vector<t_EnergyAndWeight<t_mat33, t_vec, t_real, t_size, t_cplx>> E_and_S{};
};



/**
 * variables for the expression parser
 */
template<class t_cplx>
struct t_Variable
{
	std::string name{};
	t_cplx value{};
};
// ----------------------------------------------------------------------------

}
#endif
