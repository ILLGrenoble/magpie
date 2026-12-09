/**
 * magnetic dynamics main gui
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

#ifndef __MAG_DYN_GUI_H__
#define __MAG_DYN_GUI_H__


#include <QtCore/QSettings>
#include <QtWidgets/QGridLayout>
#include <QtWidgets/QSplitter>
#include <QtWidgets/QDialog>
#include <QtWidgets/QLabel>
#include <QtWidgets/QTabWidget>
#include <QtWidgets/QTableWidget>
#include <QtWidgets/QTableWidgetItem>
#include <QtWidgets/QDoubleSpinBox>
#include <QtWidgets/QProgressBar>
#include <QtWidgets/QPushButton>
#include <QtWidgets/QSpinBox>
#include <QtWidgets/QCheckBox>
#include <QtWidgets/QComboBox>
#include <QtWidgets/QTextEdit>
#include <QtWidgets/QPlainTextEdit>
#include <QtWidgets/QLineEdit>
#include <QtWidgets/QGroupBox>
#include <QtWidgets/QMenuBar>
#include <QtWidgets/QMenu>
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	#include <QtWidgets/QAction>
	#include <QtWidgets/QActionGroup>
#else
	#include <QtGui/QAction>
	#include <QtGui/QActionGroup>
#endif

#include <qcustomplot.h>

#include <filesystem>
#include <vector>
#include <unordered_map>
#include <optional>

#include <boost/property_tree/ptree.hpp>
#include <boost/algorithm/string.hpp>

#include "tlibs2/libs/qt/numerictablewidgetitem.h"
#include "tlibs2/libs/qt/recent.h"

#include "libs/magdyn.h"
#include "libs/magffacts.h"

// tools
#include "../bz/plot.h"
#include "../bz/plot_cut.h"
#include "../bz/bz.h"
#include "../magsgbrowser/browser.h"
#include "../structfact/structfact.h"
#include "../structfact/magstructfact.h"
#include "tlibs2/tools/plot2d/plot2d.h"
#include "tlibs2/tools/plot3d/plot3d.h"

#include "gui_defs.h"
#include "widgets/graph.h"
#include "widgets/siteitem.h"

// dialogs
#include "dialogs/table_import.h"
#include "dialogs/struct_plot.h"
#include "dialogs/ground_state.h"
#include "dialogs/topology.h"
#include "dialogs/diff.h"
#include "dialogs/powder.h"
#include "dialogs/ffact.h"
#include "dialogs/dispersion3d.h"
#include "dialogs/trafos.h"
#include "dialogs/pol.h"
#include "dialogs/assign.h"
#include "dialogs/matrixelems.h"
#include "dialogs/bands.h"
#include "dialogs/notes.h"
#include "dialogs/infos.h"
#include "dialogs/glinfos.h"



struct DispersionData
{
	// momentum transfers, energy transfers and weights
	QVector<qreal> qs{}, Es{}, ws{};

	void clear()
	{
		qs.clear();
		Es.clear();
		ws.clear();
	}

	void reserve(std::size_t num)
	{
		qs.reserve(num);
		Es.reserve(num);
		ws.reserve(num);
	}
};



/**
 * magnon calculation dialog
 */
class MagDynDlg : public QDialog
{ Q_OBJECT
public:
	MagDynDlg(QWidget* pParent = nullptr);
	virtual ~MagDynDlg();

	MagDynDlg(const MagDynDlg&) = delete;
	const MagDynDlg& operator=(const MagDynDlg&) = delete;


private:
	QSettings *m_sett{};
	QMenuBar *m_menu{};
	QSplitter *m_split_inout{};
	QLabel *m_statusFixed{}, *m_status{};
	QProgressBar *m_progress{};
	QPushButton* m_btnStartStop{};

	// menu items
	QAction *m_autocalc{};
	QAction *m_use_dmi{}, *m_use_genJ{};
	QAction *m_use_field{}, *m_use_temperature{};
	QAction *m_use_formfact{};
	QAction *m_use_polcoords{};
	QAction *m_use_weights{}, *m_use_projector{};
	QAction *m_unite_degeneracies{};
	QAction *m_ignore_annihilation{};
	QAction *m_force_incommensurate{};
	QAction *m_plot_total{};
	QAction *m_plot_bands{};
	QAction *m_plot_channels{};
	QAction *m_plot_degeneracies{};
	QAction *m_plot_weights_pointsize{};
	QAction *m_plot_weights_alpha{};
	QAction *m_hamiltonian_comp[3]{};

	// recently opened files
	tl2::RecentFiles m_recent{}, m_recent_struct{};
	QMenu *m_menuOpenRecent{}, *m_menuImportStructRecent{};

	// function to call for the recent file->open menu items
	std::function<bool(const QString& filename)> m_open_func
		= [this](const QString& filename) -> bool
	{
		this->Clear(false);
		this->SetCurrentFile(filename);
		return this->Load(filename);
	};

	// function to call for the recent file->import menu items
	std::function<bool(const QString& filename)> m_import_struct_func
		= [this](const QString& filename) -> bool
	{
		this->Clear(false);
		if(boost::to_lower_copy(std::filesystem::path(filename.toStdString()).extension().string()) == ".cif")
			return this->ImportCIF(filename);
		else
			return this->ImportStructure(filename);
	};

	QGridLayout *m_maingrid{};

	// tabs
	QTabWidget *m_tabs_in{}, *m_tabs_out{};
	QTabWidget *m_tabs_recip{}, *m_tabs_setup{};

	// panels
	QWidget *m_sitespanel{}, *m_termspanel{};
	QWidget *m_samplepanel{}, *m_sampleenviropanel{};
	QWidget *m_disppanel{}, *m_hamiltonianpanel{};
	QWidget *m_coordinatespanel{}, *m_reciprocalpanel{};
	QWidget *m_varspanel{}, *m_exportpanel{};

	// sites panel
	QTableWidget *m_sitestab{};
	QSpinBox *m_extCell[3]{nullptr, nullptr, nullptr};
	QCheckBox *m_unitcell01{};

	// terms panel, ordering vector, and rotation axis
	QTableWidget *m_termstab{};
	QDoubleSpinBox *m_maxdist{};
	QSpinBox *m_maxSC{};
	QSpinBox *m_maxcouplings{};
	QDoubleSpinBox *m_ordering[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_normaxis[3]{nullptr, nullptr, nullptr};

	// sample panel
	QDoubleSpinBox *m_xtallattice[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_xtalangles[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_scatteringplane[2*3]{nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
	std::vector<std::vector<t_mat44_real>> m_SGops{};
	QComboBox *m_comboSG{};
	QCheckBox *m_checkFilterSG{};
	QLineEdit *m_editFilterSG{};
	std::string m_magsgfile{};                 // file with magnetic space groups

	// magnetic form factors
	QGroupBox *m_panelFFacts{};
	QPlainTextEdit *m_ffact{};                 // magnetic form factor formula
	QSpinBox *m_cur_ffact{}, *m_num_ffacts{};  // form factor index and number
	QComboBox *m_combo_ffacts{};               // ions from form factor table
	QLineEdit *m_editFilterFFacts{};
	std::vector<std::string> m_ffacts{};       // buffers for form factors

	// sample environment panel
	// external magnetic field
	QGroupBox *m_panelField{};
	QDoubleSpinBox *m_field_dir[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_field_mag{};
	QCheckBox *m_align_spins{}, *m_keep_spin_signs{};
	QCheckBox *m_align_ordering{};
	QComboBox *m_field_xtal_sys{};
	QDoubleSpinBox *m_rot_axis[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_rot_angle{};
	QTableWidget *m_fieldstab{};
	QCheckBox *m_checkTemperature{};
	QDoubleSpinBox *m_temperature{};           // temperature

	// scattering plane panel
	BZCutScene<t_vec3_real, t_vec2_real, t_real> *m_bzscene{};
	BZCutView<t_vec3_real, t_vec2_real, t_real> *m_bzview{};
	QComboBox *m_recip_trafo_mode{};
	QDoubleSpinBox *m_recip_trafo_axis[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_recip_trafo_delta{};

	// coordinates panel
	QTableWidget *m_coordinatestab{};

	// variables panel
	QTableWidget *m_varstab{};

	// dispersion panel
	QCustomPlot *m_plot{};
	std::vector<GraphWithWeights*> m_graphs{};
	QMenu *m_menuDisp{};
	QDoubleSpinBox *m_Q_start[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_Q_end[3]{nullptr, nullptr, nullptr};
	QSpinBox *m_num_points{};
	QDoubleSpinBox *m_weight_scale{}, *m_weight_min{}, *m_weight_max{};

	// hamiltonian panel
	QTextEdit *m_hamiltonian{};
	QDoubleSpinBox *m_Q[3]{nullptr, nullptr, nullptr};
	QSpinBox *m_Qidx{};

	// export panel
	QDoubleSpinBox *m_exportStartQ[3]{nullptr, nullptr, nullptr};
	QDoubleSpinBox *m_exportEndQ[3]{nullptr, nullptr, nullptr};
	QSpinBox *m_exportNumPoints[3]{nullptr, nullptr, nullptr};
	QComboBox *m_exportFormat{nullptr};

	// calculation kernels
	t_magdyn m_dyn{};                         // magnon dynamics calculation kernel
	t_bz m_bz{};                              // brillouin zone calculation kernel
	MagFormfactorTable<t_real> m_ff{};        // magnetic form factor table

	// dialogs
	QDialog *m_settings_dlg{};                // settings dialog
	TableImportDlg *m_table_import_dlg{};     // table import dialog
	MatrixElemsDlg *m_matrixelems_dlg{};      // dialog to choose matrix elements
	BandsDlg *m_bands_dlg{};                  // dialog to choose magnon bands
	NotesDlg *m_notes_dlg{};                  // notes dialog
	PolDlg *m_pol{};                          // polarisation calculator
	AssignDlg *m_assign_dlg{};                // coupling assignments
	InfoDlg *m_info_dlg{};                    // info dialog
	GlInfoDlg *m_glinfo_dlg{};                // gl renderer info dialog
	StructPlotDlg *m_structplot_dlg{};        // magnetic structure plotter
	GroundStateDlg *m_groundstate_dlg{};      // ground state minimiser
	TopologyDlg *m_topo_dlg{};                // topological calculations
	DiffDlg *m_diff_dlg{};                    // differentiation
	PowderDlg *m_powder_dlg{};                // powder spectra
	FormFactorDlg *m_ffact_dlg{};             // form factor plotting
	Dispersion3DDlg *m_disp3d_dlg{};          // 3d dispersion calculations
	BZPlotDlg *m_bz_dlg{};                    // 3d brillouin zone plotter

	// tools
	TrafoCalculator *m_trafos{};              // trafo calculator
	Plot2DDlg *m_plot2d{};                    // general 2d function plotter
	Plot3DDlg *m_plot3d{};                    // general 3d function plotter
	BZDlg *m_bz_tool{};                       // 3d brillouin zone tool
	StructFactDlg *m_structfact_tool{};       // nuclear structure factor tool
	MagStructFactDlg *m_magstructfact_tool{}; // magnetic structure factor tool
	SgBrowserDlg *m_sg_browser{};             // space group browser

	QWidget *m_lastFocus{};                   // widget that last had the focus


protected:
	// set up gui
	void CreateMainWindow();
	void CreateMenuBar();
	void InitResources();

	// set up dialogs
	void ShowInfoDlg(bool only_create = false);
	void ShowGlInfoDlg(bool only_create = false);
	void ShowMatrixElemsDlg(bool only_create = false);
	void ShowBandsDlg(bool only_create = false);
	void ShowNotesDlg(bool only_create = false);
	void ShowAssignDlg(bool only_create = false);
	void ShowStructPlotDlg(bool only_create = false);
	void ShowGroundStateDlg(bool only_create = false);
	void ShowTopologyDlg(bool only_create = false);
	void ShowDiffDlg(bool only_create = false);
	void ShowPowderDlg(bool only_create = false);
	void ShowFormFactorDlg(bool only_create = false);
	void ShowDispersion3DDlg(bool only_create = false);
	void ShowBZ3DDlg(bool only_create = false);
	void ShowSettingsDlg();
	void InitSettingsDlg();
	void InitSettings();

	// set up input panels
	void CreateSitesPanel();
	void CreateExchangeTermsPanel();
	void CreateSamplePanel();
	void CreateVariablesPanel();
	void CreateSampleEnvPanel();

	void CreateReciprocalPanel();
	void CreateCoordinatesPanel();

	// set up output panels
	void CreateDispersionPanel();
	void CreateHamiltonPanel();
	void CreateExportPanel();

	// actions
	void PopulateSpaceGroups(bool init = false);
	void PopulateFormFactors();
	void PlotFormFactors();
	void EnableFormFactors(bool enable);

	void SyncSiteComboBoxes();
	void SyncSiteComboBox(SitesComboBox* combo, const std::string& selected_site);
	SitesComboBox* CreateSitesComboBox(const std::string& selected_site);

	void SetCurrentField();
	void SetCurrentCoordinate(int which = 0);
	void EnableField(bool enable);

	void EnableTemperature(bool enable);

	std::vector<t_magdyn::Variable> GetVariables() const;
	t_size ReplaceValueWithVariable(const std::string& var, const t_cplx& val);
	t_size ReplaceValuesWithVariables();

	std::pair<t_vec3_real, t_vec3_real> GetDispersionQ() const;
	std::pair<t_real, t_real> GetDispersionE() const;
	void ClearDispersion(bool replot = false);
	void Clear(bool recalc = true);

	void Load();
	void Save();
	void SaveAs();

	void ImportCIF();
	void ImportStructure();
	void ExportToSunny();
	void ExportToSpinW();
	void ExportToPySpinW();
	void ExportToScript();
	void ExportSQE();

	void SavePlotFigure();
	void SaveDispersion(bool as_scr = false);
	void SaveMultiDispersion(bool as_scr = false);

	void MirrorAtoms();
	void RotateField(const t_vec3_real& axis, t_real angle);
	void RotateDispersionQs(const t_vec3_real& axis, t_real angle);
	void TranslateDispersionQs(const t_vec3_real& axis, t_real delta);
	void ScaleDispersionQs(t_real factor);
	void GenerateSitesFromSG();
	void GenerateCouplingsFromSG();
	void GeneratePossibleCouplings();
	void ExtendStructure();
	const std::vector<t_mat44_real>& GetSymOpsForCurrentSG(bool show_err = true) const;

	// transfer sites and terms from the kernel
	void SyncSitesFromKernel(boost::optional<const boost::property_tree::ptree&> extra_infos = boost::none);
	void SyncTermsFromKernel(boost::optional<const boost::property_tree::ptree&> extra_infos = boost::none);
	void RemoveUnusedSites(bool sync = true);  // remove sites without any coupling
	void RemoveUnusedTerms(bool sync = true);  // remove terms without coupling constants
	void SyncSymmetryIndicesFromKernel();
	void SyncToKernel();         // transfer all data to the kernel
	void CalcSymmetryIndices(bool sync = true);  // assign symmetry groups to sites and couplings
	void SortTerms(bool sync = true);            // sort couplings by their lengths
	void CalcAll();              // syncs sites and terms and calculates all dynamics
	void CalcBZ();               // calculate brillouin zone and cut
	void SetKernel(const t_magdyn* dyn, bool sync_sites = true, bool sync_terms = true, bool sync_idx = true);

	// general table operations
	void MoveTabItemUp(QTableWidget *pTab);
	void MoveTabItemDown(QTableWidget *pTab);
	void ShowTableContextMenu(QTableWidget *pTab, QMenu *pMenu, QMenu *pMenuNoItem, const QPoint& pt);
	std::vector<int> GetSelectedRows(QTableWidget *pTab, bool sort_reversed = false) const;

	// add a site to the table
	void AddSiteTabItem(int row = -1,
		const std::string& name = "", t_size sym_idx = 0, t_size ffact_idx = 0,
		const std::string& x = "0", const std::string& y = "0", const std::string& z = "0",
		const std::string& sx = "0", const std::string& sy = "0", const std::string& sz = "1",
		const std::string& S = "1",
		const std::string& sox = "auto", const std::string& soy = "auto", const std::string& soz = "auto",
		const std::string& rgb = "auto");

	// add a coupling to the table
	void AddTermTabItem(int row = -1,
		const std::string& name = "", t_size sym_idx = 0,
		const std::string& atom_1 = "", const std::string& atom_2 = "",
		const std::string& dist_x = "0", const std::string& dist_y = "0", const std::string& dist_z = "0",
		const std::string& J = "0",
		const std::string& dmi_x = "0", const std::string& dmi_y = "0", const std::string& dmi_z = "0",
		const std::string& gen_xx = "0", const std::string& gen_xy = "0", const std::string& gen_xz = "0",
		const std::string& gen_yx = "0", const std::string& gen_yy = "0", const std::string& gen_yz = "0",
		const std::string& gen_zx = "0", const std::string& gen_zy = "0", const std::string& gen_zz = "0",
		const std::string& rgb = "#00bf00");

	// add a variable to the table
	void AddVariableTabItem(int row = -1,
		const std::string& name = "",
		const t_cplx& var = t_cplx{0, 0});

	// add a coordinate to the table
	void AddCoordinateTabItem(int row = -1,
		const std::string& name = "",
		t_real h = 0., t_real k = 0., t_real l = 1.);

	// add a magnetic field to the table
	void AddFieldTabItem(int row = -1,
		t_real Bh = 0., t_real Bk = 0., t_real Bl = 1.,
		t_real Bmag = 1.);

	void DelTabItem(QTableWidget *pTab, int begin = -2, int end = -2);
	void DelIdentTabItems(QTableWidget *pTab, int idx_col);
	void UpdateVerticalHeader(QTableWidget *pTab);

	void SitesSelectionChanged();
	void TermsSelectionChanged();
	void VariablesSelectionChanged();
	void FieldsSelectionChanged();
	void CoordinatesSelectionChanged();

	void SitesTableItemChanged(QTableWidgetItem *item);
	void TermsTableItemChanged(QTableWidgetItem *item);
	void VariablesTableItemChanged(QTableWidgetItem *item);

	// reciprocal space plot
	void BZCutMouseMoved(t_real x, t_real y);
	void BZCutMouseClicked(int buttons, t_real x, t_real y);
	void ReducePathBZ();

	// plotter functions
	void PlotDispersion();
	void PlotMouseMove(QMouseEvent* evt);
	void PlotMousePress(QMouseEvent* evt);

	virtual void mousePressEvent(QMouseEvent *evt) override;
	virtual void closeEvent(QCloseEvent *evt) override;
	virtual void dragEnterEvent(QDragEnterEvent *evt) override;
	virtual void dropEvent(QDropEvent *evt) override;

	// table importer
	void ShowTableImporter();
	void ImportAtoms(const std::vector<TableImportAtom>&, bool clear_existing = true);
	void ImportCouplings(const std::vector<TableImportCoupling>&, bool clear_existing = true);

	// disable/enable gui input for threaded operations
	void EnableInput(bool enable = true);

	// get the site corresponding to the given table index
	const t_site* GetSiteFromTableIndex(int idx) const;

	// get the coupling corresponding to the given table index
	const t_term* GetTermFromTableIndex(int idx) const;

	void ShowError(const QString& msg, bool critical = true) const;
	void ShowError(const char* msg, bool critical = true) const;


public:
	bool Load(const QString& filename, bool calc_dynamics = true);
	bool Save(const QString& filename);

	bool CalcGroundState();

	bool ImportCIF(const QString& filename);
	bool ImportStructure(const QString& filename);
	bool ExportToSunny(const QString& filename);
	bool ExportToSpinW(const QString& filename);
	bool ExportToPySpinW(const QString& filename);
	bool ExportToScript(const QString& filename);
	bool ExportSQE(const QString& filename);

	void SetCurrentFileAndDir(const QString& filename);
	void SetCurrentFile(const QString& filename);

	void SetNumQPoints(t_size num_Q_pts);
	void SetCoordinates(const std::optional<t_vec3_real>& Qi,
		const std::optional<t_vec3_real>& Qf, bool calc_dynamics = true);

	void CalcDispersion();
	void CalcHamiltonian();


private:
	int m_sites_cursor_row { -1 };
	int m_terms_cursor_row { -1 };
	int m_variables_cursor_row { -1 };
	int m_fields_cursor_row { -1 };
	int m_coordinates_cursor_row { -1 };

	bool m_ignoreCalc { true };
	bool m_ignoreSitesCalc { false };
	std::atomic<bool> m_stopRequested { false };
	bool m_inputEnabled { true };     // "calc" behaves as start or stop button?
	bool m_needsBZCalc { true };      // brillouin zone needs to be recalculated

	// optional features
	bool m_allow_ortho_spin { false };
	bool m_allow_general_J { false };

	// data for dispersion plot
	DispersionData m_disp_data{};                // total dispersion
	std::vector<DispersionData> m_bands_data{};  // individual bands
	t_vec3_real m_Qvec_cursor { tl2::zero<t_vec3_real>(3) };
	// polarisation channels
	QVector<qreal> m_qs_data_channel[2*3*3]{}, m_Es_data_channel[2*3*3]{}, m_ws_data_channel[2*3*3]{};
	t_real m_ws_total_channel[2*3*3]{};  // total weight in channel
	QVector<int> m_degen_data{};
	t_size m_Q_idx{};                 // plot Q axis
	t_real m_Q_min{}, m_Q_max{};      // plot Q axis range
	t_real m_E_min{}, m_E_max{};      // plot E axis range


protected slots:
	void DispersionQChanged(bool calc_dyn = true);
	void AssignCouplingsBySymmetryIndex(t_size symmidx,
		const std::string* J, const std::string* DMI, const std::string* Js);


public slots:
	void SelectSite(const std::string& site);
	void DeleteSite(const std::string& site);
	void FlipSiteSpin(const std::string& site);

	void SelectTerm(const std::string& term);
	void DeleteTerm(const std::string& term);


signals:
	void HighlightSites(const std::vector<std::string>& sites);
	void HighlightTerms(const std::vector<std::string>& terms);
};


#endif
