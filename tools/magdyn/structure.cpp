/**
 * magnetic dynamics -- calculations for sites and coupling terms
 * @author Tobias Weber <tweber@ill.fr>
 * @date 2022 - 2026
 * @license GPLv3, see 'LICENSE' file
 *
 * ----------------------------------------------------------------------------
 * magpie & mag-core
 * Copyright (C) 2018-2026  Tobias WEBER (Institut Laue-Langevin (ILL),
 *                          Grenoble, France).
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

#include <boost/scope_exit.hpp>

#include "magdyn.h"
#include "tlibs2/libs/str.h"

#include <iostream>

using t_numitem = tl2::NumericTableWidgetItem<t_real>;



/**
 * creates the vector of symmetry matrices (if init is true),
 * and the entries of the space group combo box, which might be filtered
 */
void MagDynDlg::PopulateSpaceGroups(bool init)
{
	if(!m_comboSG)
		return;

	BOOST_SCOPE_EXIT(this_)
	{
		this_->m_ignoreCalc = false;
		if(this_->m_autocalc->isChecked())
			this_->CalcAll();
	} BOOST_SCOPE_EXIT_END
	m_ignoreCalc = true;

	// get currently selected space group index
	std::optional<unsigned int> selected_index;
	if(m_comboSG->count())
		selected_index = m_comboSG->itemData(m_comboSG->currentIndex()).toInt();

	// get space groups and symops
	auto spacegroups = sym::get_sgs<t_mat44_real>();

	if(init)
	{
		m_SGops.clear();
		m_SGops.reserve(spacegroups.size());
	}

	m_comboSG->clear();

	std::string filter = tl2::trimmed(m_editFilterSG->text().toStdString());
	bool do_filter = m_checkFilterSG->isChecked() && filter.length();

	unsigned int sg_idx = 0;
	int combo_idx_to_select = -1;
	for(auto [sgnum, descr, ops] : spacegroups)
	{
		// filter out non-wanted space groups
		bool ignore_sg = false;
		if(do_filter && descr.find(filter) == std::string::npos &&
			tl2::remove_char(descr, ' ').find(filter) == std::string::npos)
		{
			ignore_sg = true;
		}

		if(!ignore_sg)
		{
			// keep last selection
			if(selected_index && sg_idx == *selected_index)
				combo_idx_to_select = m_comboSG->count();

			// add new space group
			m_comboSG->addItem(descr.c_str(), sg_idx);
			m_comboSG->setItemData(sg_idx, sgnum, Qt::UserRole + 1);
		}

		if(init)
			m_SGops.emplace_back(std::move(ops));
		++sg_idx;
	}

	if(combo_idx_to_select >= 0)
		m_comboSG->setCurrentIndex(combo_idx_to_select);
}



/**
 * creates the entries of the form factor combo box, which might be filtered
 */
void MagDynDlg::PopulateFormFactors()
{
	if(!m_combo_ffacts)
		return;

	// get currently selected form factor index
	std::optional<unsigned int> selected_index;
	if(m_combo_ffacts->count())
		selected_index = m_combo_ffacts->itemData(m_combo_ffacts->currentIndex()).toInt();

	m_combo_ffacts->clear();

	std::string filter = tl2::trimmed(m_editFilterFFacts->text().toStdString());
	bool do_filter = filter.length();

	unsigned int ff_idx = 0;
	int combo_idx_to_select = -1;
	for(const auto& ffact : m_ff.GetFormfactors())
	{
		const std::string& name = ffact.name;

		// filter out non-wanted form factors
		bool ignore_ff = false;
		if(do_filter && name.find(filter) == std::string::npos)
			ignore_ff = true;

		if(!ignore_ff)
		{
			// keep last selection
			if(selected_index && ff_idx == *selected_index)
				combo_idx_to_select = m_combo_ffacts->count();

			// add new form factor
			m_combo_ffacts->addItem(name.c_str(), ff_idx);
		}

		++ff_idx;
	}

	if(combo_idx_to_select >= 0)
		m_combo_ffacts->setCurrentIndex(combo_idx_to_select);
}



/**
 * flip the coordinates of the magnetic site positions
 * (e.g. to get the negative phase factor for weights)
 */
void MagDynDlg::MirrorAtoms()
{
	BOOST_SCOPE_EXIT(this_)
	{
		this_->m_ignoreCalc = false;
		if(this_->m_autocalc->isChecked())
			this_->CalcAll();
	} BOOST_SCOPE_EXIT_END
	m_ignoreCalc = true;

	// iterate the magnetic sites
	for(int row = 0; row < m_sitestab->rowCount(); ++row)
	{
		auto *pos_x = static_cast<t_numitem*>(m_sitestab->item(row, COL_SITE_POS_X));
		auto *pos_y = static_cast<t_numitem*>(m_sitestab->item(row, COL_SITE_POS_Y));
		auto *pos_z = static_cast<t_numitem*>(m_sitestab->item(row, COL_SITE_POS_Z));

		if(!pos_x || !pos_y || !pos_z)
		{
			std::cerr << "Invalid entry in sites table row "
				<< row << "." << std::endl;
			continue;
		}

		pos_x->SetValue(-pos_x->GetValue());
		pos_y->SetValue(-pos_y->GetValue());
		pos_z->SetValue(-pos_z->GetValue());
	}
}



/**
 * set selected field as current
 */
void MagDynDlg::SetCurrentField()
{
	if(m_fields_cursor_row < 0 || m_fields_cursor_row >= m_fieldstab->rowCount())
		return;

	const auto* Bh = static_cast<t_numitem*>(
		m_fieldstab->item(m_fields_cursor_row, COL_FIELD_H));
	const auto* Bk = static_cast<t_numitem*>(
		m_fieldstab->item(m_fields_cursor_row, COL_FIELD_K));
	const auto* Bl = static_cast<t_numitem*>(
		m_fieldstab->item(m_fields_cursor_row, COL_FIELD_L));
	const auto* Bmag = static_cast<t_numitem*>(
		m_fieldstab->item(m_fields_cursor_row, COL_FIELD_MAG));

	if(!Bh || !Bk || !Bl || !Bmag)
		return;

	m_ignoreCalc = true;
	BOOST_SCOPE_EXIT(this_)
	{
		this_->m_ignoreCalc = false;
		if(this_->m_autocalc->isChecked())
			this_->CalcAll();
	} BOOST_SCOPE_EXIT_END

	m_field_dir[0]->setValue(Bh->GetValue());
	m_field_dir[1]->setValue(Bk->GetValue());
	m_field_dir[2]->setValue(Bl->GetValue());
	m_field_mag->setValue(Bmag->GetValue());
}



/**
 * generate magnetic sites form the space group symmetries
 */
void MagDynDlg::GenerateSitesFromSG()
{
	try
	{
		const auto& symops = GetSymOpsForCurrentSG();

		SyncToKernel();
		m_dyn.SymmetriseMagneticSites(symops);
		SyncSitesFromKernel();

		if(m_autocalc->isChecked())
			CalcAll();
	}
	catch(const std::exception& ex)
	{
		ShowError(ex.what());
	}
}



/**
 * generate exchange terms from space group symmetries
 */
void MagDynDlg::GenerateCouplingsFromSG()
{
	try
	{
		const auto& symops = GetSymOpsForCurrentSG();

		SyncToKernel();
		m_dyn.SymmetriseExchangeTerms(symops);
		SyncTermsFromKernel();

		if(m_autocalc->isChecked())
			CalcAll();
	}
	catch(const std::exception& ex)
	{
		ShowError(ex.what());
	}
}



/**
 * change all couplings of a certain symmetry index
 */
void MagDynDlg::AssignCouplingsBySymmetryIndex(t_size symmidx,
	const std::string* J, const std::string* DMI, const std::string* Js)
{

	//m_dyn.CalcSymmetryIndices(GetSymOpsForCurrentSG());
	t_size num_assigned = m_dyn.AssignCouplingsBySymmetryIndex(symmidx, J, DMI, Js);

	// status message
	QString assigned_msg = num_assigned > 0
		? QString("Assigned %1 couplings.").arg(num_assigned)
		: "No couplings assigned.";
	if(m_assign_dlg)  // TODO: emit a signal instead
		m_assign_dlg->SetStatusMessage(assigned_msg);

	if(!num_assigned)
	{
		m_status->setText(assigned_msg);
		return;
	}

	//SyncSymmetryIndicesFromKernel();
	SyncTermsFromKernel();

	if(m_autocalc->isChecked())
	{
		CalcDispersion();
		CalcHamiltonian();
	}

	m_status->setText(assigned_msg);
}



/**
 * extend the unit cell by copying the existing elements
 */
void MagDynDlg::ExtendStructure()
{
	try
	{
		t_size x_size = m_extCell[0]->value();
		t_size y_size = m_extCell[1]->value();
		t_size z_size = m_extCell[2]->value();

		bool remove_duplicates = true;
		bool flip_spin = false;

		SyncToKernel();
		m_dyn.ExtendStructure(x_size, y_size, z_size,
			remove_duplicates, flip_spin);
		SyncSitesFromKernel();
		SyncTermsFromKernel();

		if(m_autocalc->isChecked())
			CalcAll();
	}
	catch(const std::exception& ex)
	{
		ShowError(ex.what());
	}
}



/**
 * generate possible couplings up to a certain distance
 */
void MagDynDlg::GeneratePossibleCouplings()
{
	try
	{
		const auto& symops = GetSymOpsForCurrentSG();

		t_real dist_max = m_maxdist->value();
		t_size sc_max = m_maxSC->value();
		t_size couplings_max = m_maxcouplings->value();

		SyncToKernel();
		m_dyn.GeneratePossibleExchangeTerms(dist_max, sc_max, couplings_max);
		m_dyn.CalcSymmetryIndices(symops);
		SyncTermsFromKernel();

		if(m_autocalc->isChecked())
			CalcAll();
	}
	catch(const std::exception& ex)
	{
		ShowError(ex.what());
	}
}



/**
 * get the symmetry operators for the currently selected space group
 */
const std::vector<t_mat44_real>& MagDynDlg::GetSymOpsForCurrentSG(bool show_err) const
{
	// current space group index
	int sgidx = m_comboSG->itemData(m_comboSG->currentIndex()).toInt();

	if(sgidx < 0 || t_size(sgidx) >= m_SGops.size())
	{
		if(show_err)
		{
			std::ostringstream ostrErr;
			ostrErr << "Invalid space group selected, index: " << sgidx << ".";
			ShowError(ostrErr.str().c_str());
		}

		// return empty symop list
		static const std::vector<t_mat44_real> nullvec{};
		return nullvec;
	}

	return m_SGops[sgidx];
}



/**
 * open the table import dialog
 */
void MagDynDlg::ShowTableImporter()
{
	if(!m_table_import_dlg)
	{
		m_table_import_dlg = new TableImportDlg(this, m_sett);

		connect(m_table_import_dlg, &TableImportDlg::SetAtomsSignal,
			this, &MagDynDlg::ImportAtoms);
		connect(m_table_import_dlg, &TableImportDlg::SetCouplingsSignal,
			this, &MagDynDlg::ImportCouplings);
	}

	m_table_import_dlg->show();
	m_table_import_dlg->raise();
	m_table_import_dlg->activateWindow();
}



/**
 * import magnetic site positions from table dialog
 */
void MagDynDlg::ImportAtoms(const std::vector<TableImportAtom>& atompos_vec,
	bool clear_existing)
{
	BOOST_SCOPE_EXIT(this_)
	{
		this_->m_ignoreCalc = false;
		if(this_->m_autocalc->isChecked())
			this_->CalcAll();
	} BOOST_SCOPE_EXIT_END
	m_ignoreCalc = true;

	// remove existing sites
	if(clear_existing)
		DelTabItem(m_sitestab, -1);

	for(const TableImportAtom& atompos : atompos_vec)
	{
		std::string S[3] = { "0", "0", "1" };
		std::string Smag = "1";
		t_size sym_idx = 0;  // TODO
		t_size ffact_idx = 0;

		for(std::size_t i = 0; i < 3; ++i)
		{
			if(atompos.S[i] != "")
				S[i] = atompos.S[i];
			if(atompos.Smag != "")
				Smag = atompos.Smag;
		}

		AddSiteTabItem(-1, atompos.name, sym_idx, ffact_idx,
			atompos.pos[0], atompos.pos[1], atompos.pos[2],
			S[0], S[1], S[2], Smag);
	}
}



/**
 * import magnetic couplings from table dialog
 */
void MagDynDlg::ImportCouplings(const std::vector<TableImportCoupling>& couplings,
	bool clear_existing)
{
	BOOST_SCOPE_EXIT(this_)
	{
		this_->m_ignoreCalc = false;
		if(this_->m_autocalc->isChecked())
			this_->CalcAll();
	} BOOST_SCOPE_EXIT_END
	m_ignoreCalc = true;

	// remove existing couplings
	if(clear_existing)
		DelTabItem(m_termstab, -1);

	for(const TableImportCoupling& coupling : couplings)
	{
		t_size atom_1 = 0, atom_2 = 0;
		t_size sym_idx = 0;  // TODO

		if(coupling.atomidx1) atom_1 = *coupling.atomidx1;
		if(coupling.atomidx2) atom_2 = *coupling.atomidx2;

		std::string atom_1_name = tl2::var_to_str(atom_1);
		std::string atom_2_name = tl2::var_to_str(atom_2);

		// get the site names from the table
		if((int)atom_1 < m_sitestab->rowCount())
		{
			if(auto *name = m_sitestab->item(atom_1, COL_SITE_NAME); name)
				atom_1_name = name->text().toStdString();
		}
		if((int)atom_2 < m_sitestab->rowCount())
		{
			if(auto *name = m_sitestab->item(atom_2, COL_SITE_NAME); name)
				atom_2_name = name->text().toStdString();
		}

		AddTermTabItem(-1, coupling.name, sym_idx,
			atom_1_name, atom_2_name,
			coupling.d[0], coupling.d[1], coupling.d[2], coupling.J,
			coupling.dmi[0], coupling.dmi[1], coupling.dmi[2],
			coupling.Jgen[0], coupling.Jgen[1], coupling.Jgen[2],
			coupling.Jgen[3], coupling.Jgen[4], coupling.Jgen[5],
			coupling.Jgen[6], coupling.Jgen[7], coupling.Jgen[8]);
	}
}



/**
 * assign symmetry groups to sites and couplings
 */
void MagDynDlg::CalcSymmetryIndices(bool sync)
{
	m_dyn.CalcSymmetryIndices(GetSymOpsForCurrentSG());

	if(sync)
		SyncSymmetryIndicesFromKernel();
}



/**
 * sort couplings by their lengths
 */
void MagDynDlg::SortTerms(bool sync)
{
	m_dyn.SortExchangeTerms();

	if(sync)
		SyncTermsFromKernel();
}



/**
 * remove terms without coupling constants
 */
void MagDynDlg::RemoveUnusedTerms(bool sync)
{
	m_dyn.RemoveUnusedExchangeTerms();

	if(sync)
		SyncTermsFromKernel();
}



/**
 * remove terms without coupling constants
 */
void MagDynDlg::RemoveUnusedSites(bool sync)
{
	m_dyn.RemoveUnusedMagneticSites();

	if(sync)
	{
		SyncSitesFromKernel();
		SyncTermsFromKernel();
	}
}



/**
 * calculate brillouin zone and cut
 */
void MagDynDlg::CalcBZ()
{
	if(m_ignoreCalc)
		return;

	const t_mat33_real& xtalA = m_dyn.GetCrystalATrafo();
	const t_mat33_real& xtalB = m_dyn.GetCrystalBTrafo();

	m_bz.SetEps(g_eps);
	m_bz.SetSymOps(GetSymOpsForCurrentSG(), false);
	m_bz.SetCrystalA(xtalA);
	m_bz.SetCrystalB(xtalB);

	m_bz.CalcPeaks(g_bz_calc_order, false /*invA*/, false /*cut*/);
	m_bz.CalcPeaks(g_bz_draw_order, false /*invA*/, true /*cut*/);
	m_bz.CalcPeaksInvA();
	m_bz.CalcPeaksRtree();

	// get plane coordinate system
	const t_vec3_real* plane = m_dyn.GetScatteringPlane();
	t_real plane_d = 0.;

	// calculate brillouin zone
	if(!m_bz.CalcBZ())
	{
		std::cerr << "Error calculating Brillouin zone." << std::endl;
		return;
	}

	// calculate brillouin zone cut
	if(!m_bz.CalcBZCut(plane[0], plane[2], plane_d, true))
	{
		std::cerr << "Error calculating Brillouin zone cut." << std::endl;
		return;
	}

	// draw brillouin zone
	if(m_bz_dlg)
	{
		m_bz_dlg->SetABTrafo(xtalA, xtalB);
		m_bz_dlg->SetEps(g_eps);
		m_bz_dlg->SetPrecGui(g_prec_gui);

		// clear old plot
		m_bz_dlg->Clear();

		// add gamma point
		std::size_t idx000 = m_bz.Get000Peak();
		const std::vector<t_vec4_real>& Qs_invA = m_bz.GetPeaks(true);
		if(idx000 < Qs_invA.size())
			m_bz_dlg->AddBraggPeak(tl2::convert<t_vec3_real>(Qs_invA[idx000], 3));

		// add voronoi vertices forming the vertices of the BZ
		for(const t_vec4_real& voro : m_bz.GetVertices())
			m_bz_dlg->AddVoronoiVertex(tl2::convert<t_vec3_real>(voro, 3));

		// add voronoi bisectors
		m_bz_dlg->AddTriangles(
			tl2::convert<t_vec3_real>(m_bz.GetAllTriangles(), 3),
			&m_bz.GetAllTrianglesFaceIndices());

		// scattering plane
		m_bz_dlg->SetPlane(
			tl2::convert<t_vec3_real>(tl2::col<t_mat44_real, t_vec4_real>(m_bz.GetCutPlane(), 2), 3),  // normal
			m_bz.GetCutPlaneD());  // distance, here: 0
	}

	// draw brillouin zone cut
	if(m_bzscene)
	{
		auto peaks_on_plane_rlu = tl2::convert<t_vec3_real>(m_bz.GetPeaksOnPlane(false), 3);

		m_bzscene->SetEps(g_eps);
		m_bzscene->SetPrecGui(g_prec_gui);
		m_bzscene->ClearAll();
		m_bzscene->AddCut(m_bz.GetConvertedCutLines<t_vec3_real>(false));
		m_bzscene->AddPeaks(tl2::convert<t_vec3_real>(m_bz.GetPeaksOnPlane(true), 3), &peaks_on_plane_rlu);

		m_bzview->Centre();
	}

	m_needsBZCalc = false;
}



/**
 * mouse cursor moved
 */
void MagDynDlg::BZCutMouseMoved(t_real x, t_real y)
{
	auto [QinvA, Qrlu] = m_bz.GetBZCutQ(x, y);
	if(Qrlu.size() < 3 || QinvA.size() < 3)
		return;
	std::vector<t_vec4_real> closest = m_bz.GetClosestPeaks(Qrlu);

	std::ostringstream ostr;
	ostr.precision(g_prec_gui);

	ostr << "Q = (" << Qrlu[0] << ", " << Qrlu[1] << ", " << Qrlu[2] << ") rlu";
	ostr << " = (" << QinvA[0] << ", " << QinvA[1] << ", " << QinvA[2] << ") Å⁻¹.";

	if(closest.size() == 1)
	{
		t_vec4_real vec = closest[0];
		tl2::set_eps_0(vec, g_eps);

		ostr << " G = (" << vec[0] << ", " << vec[1] << ", " << vec[2] << ") rlu.";
	}
	else if(closest.size() == 2)
	{
		t_vec4_real vec0 = closest[0];
		t_vec4_real vec1 = closest[1];
		tl2::set_eps_0(vec0, g_eps);
		tl2::set_eps_0(vec1, g_eps);

		ostr << " On zone boundary between "
			<< " G_1 = (" << vec0[0] << ", " << vec0[1] << ", " << vec0[2] << ") rlu and "
			<< " G_1 = (" << vec1[0] << ", " << vec1[1] << ", " << vec1[2] << ") rlu.";
	}
	else if(closest.size() > 2)
	{
		ostr << " On zone corner.";
	}

	m_status->setText(ostr.str().c_str());
}



/**
 * mouse clicked
 */
void MagDynDlg::BZCutMouseClicked(int /*buttons*/, t_real /*x*/, t_real /*y*/)
{
}



/**
 * reduce the current scan path to the first brillouin zone
 */
void MagDynDlg::ReducePathBZ()
{
	auto [Q_start, Q_end] = GetDispersionQ();
	t_vec3_real Q_mid = Q_start + 0.5*(Q_end - Q_start);

	std::vector<t_vec4_real> closest = m_bz.GetClosestPeaks(Q_mid);
	if(closest.size() == 0)
		return;

	Q_start -= tl2::convert<t_vec3_real>(closest[0], 3);
	Q_end -= tl2::convert<t_vec3_real>(closest[0], 3);

	SetCoordinates(Q_start, Q_end, true);
}



/**
 * plot the current form factor formulas
 */
void MagDynDlg::PlotFormFactors()
{
	if(!m_ffact_dlg)
		return;

	m_ffact_dlg->PlotFormFactors(m_ffacts);
}



bool MagDynDlg::CalcGroundState()
{
	if(!m_dyn.CalcGroundState(nullptr, true, nullptr))
	{
		ShowError("Could not find ground state.", true);
		return false;
	}

	return true;
}
