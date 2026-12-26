/**
 * magnetic dynamics -- berry curvature map
 * @author Tobias Weber <tweber@ill.fr>
 * @date October 2026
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
#include <boost/asio.hpp>
namespace asio = boost::asio;

#include <mutex>
#include <memory>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <cstdlib>
#include <limits>
#include <ranges>

#include <QtWidgets/QGridLayout>
#include <QtWidgets/QDialogButtonBox>
#include <QtWidgets/QFileDialog>

#include "topology.h"

#include "tlibs2/libs/algos.h"
#include "tlibs2/libs/str.h"
#include "libs/helpers.h"


// ============================================================================
// calculate berry curvature map
// ============================================================================

/**
 * create the panel for the berry curvature tab
 */
QWidget* TopologyDlg::CreateBerryCurvatureMapPanel()
{
	QWidget *panel = new QWidget(this);

	// plotter
	m_plot_bcm = new QCustomPlot(panel);
	m_plot_bcm->setFont(font());
	m_plot_bcm->xAxis->setLabel("Momentum Transfer along Q Direction 1");
	m_plot_bcm->yAxis->setLabel("Momentum Transfer along Q Direction 2");
	m_plot_bcm->setInteraction(QCP::iRangeDrag, true);
	m_plot_bcm->setInteraction(QCP::iRangeZoom, true);
	m_plot_bcm->setSelectionRectMode(QCP::srmZoom);
	m_plot_bcm->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Expanding});

	m_plot_colour_layout_bcm = new QCPLayoutGrid();
	QCPMarginGroup *margins = new QCPMarginGroup(m_plot_bcm);

	m_plot_bcm->plotLayout()->addElement(0, 1, m_plot_colour_layout_bcm);
	m_plot_bcm->axisRect()->setMarginGroup(QCP::msTop | QCP::msBottom, margins);

	QColor colourEmpty("#ffffff");
	QColor colourInvalid("#aaaaaa");
	QColor colourPositive("#990000");
	QColor colourNegative("#000099");

	for(int cb_idx : { 0, 1 })
	{
		m_plot_colour_bcm[cb_idx] = new QCPColorScale(m_plot_bcm);
		m_plot_colour_bcm[cb_idx]->axis()->setScaleType(QCPAxis::stLinear);
		m_plot_colour_bcm[cb_idx]->setRangeDrag(true);
		m_plot_colour_bcm[cb_idx]->setRangeZoom(true);
		m_plot_colour_bcm[cb_idx]->setType(QCPAxis::atRight);
		m_plot_colour_bcm[cb_idx]->setMarginGroup(cb_idx == 0 ? QCP::msTop : QCP::msBottom, margins);
		m_plot_colour_bcm[cb_idx]->axis()->axisRect()->setMarginGroup(QCP::msRight, margins);
		m_plot_colour_layout_bcm->addElement(cb_idx, 0, m_plot_colour_bcm[cb_idx]);

		m_plot_map_bcm[cb_idx] = new QCPColorMap(m_plot_bcm->xAxis, m_plot_bcm->yAxis);
		m_plot_map_bcm[cb_idx]->setDataScaleType(QCPAxis::stLinear);
		m_plot_map_bcm[cb_idx]->setTightBoundary(true);
		m_plot_map_bcm[cb_idx]->setColorScale(m_plot_colour_bcm[cb_idx]);
		m_plot_map_bcm[cb_idx]->setInterpolate(true);

		QCPColorGradient grad;
		grad.clearColorStops();
		grad.setNanHandling(QCPColorGradient::nhNanColor);
		grad.setNanColor(colourInvalid);
		if(cb_idx == 0)
		{
			//grad = QCPColorGradient::gpHot;
			grad.setColorStopAt(0., colourEmpty);
			grad.setColorStopAt(1., colourPositive);

			m_plot_colour_bcm[cb_idx]->axis()->setLabel("Pos. Berry Curvature B");
		}
		else
		{
			//grad = QCPColorGradient::gpCold;
			grad.setColorStopAt(0., colourNegative);
			grad.setColorStopAt(1., colourEmpty);
			grad.setNanHandling(QCPColorGradient::nhTransparent);

			m_plot_colour_bcm[cb_idx]->axis()->setLabel("Neg. Berry Curvature B");
		}
		m_plot_map_bcm[cb_idx]->setGradient(grad);
	}

	// context menu for plotter
	m_menuPlot_bcm = new QMenu("Plotter", panel);
	QAction *acRescalePlot = new QAction("Rescale Axes", m_menuPlot_bcm);
	QAction *acUseLog = new QAction("Logarithmic", m_menuPlot_bcm);
	QAction *acSaveFigure = new QAction("Save Figure...", m_menuPlot_bcm);
	QAction *acSaveData = new QAction("Save Data...", m_menuPlot_bcm);
	QAction *acSetStart = new QAction("Set Cursor to 1D Start Coordinate", m_menuPlot_bcm);
	QAction *acSetEnd = new QAction("Set Cursor to 1D End Coordinate", m_menuPlot_bcm);

	acUseLog->setCheckable(true);
	acUseLog->setChecked(false);

	if(g_use_icons)
	{
		acSaveFigure->setIcon(QIcon::fromTheme("image-x-generic"));
		acSaveData->setIcon(QIcon::fromTheme("text-x-generic"));
	}

	m_imag_bcm = new QAction("Show Imaginary B Component", m_menuPlot_bcm);
	m_imag_bcm->setCheckable(true);
	m_imag_bcm->setChecked(false);
	m_imag_bcm->setToolTip("Show the imaginary component of the Berry curvature.");

	m_menuPlot_bcm->addAction(acRescalePlot);
	m_menuPlot_bcm->addAction(acUseLog);
	m_menuPlot_bcm->addSeparator();
	m_menuPlot_bcm->addAction(acSaveFigure);
	m_menuPlot_bcm->addAction(acSaveData);
	m_menuPlot_bcm->addSeparator();
	m_menuPlot_bcm->addAction(acSetStart);
	m_menuPlot_bcm->addAction(acSetEnd);
	m_menuPlot_bcm->addSeparator();
	m_menuPlot_bcm->addAction(m_imag_bcm);

	m_Q_origin_bcm[0] = new QDoubleSpinBox(panel);
	m_Q_origin_bcm[1] = new QDoubleSpinBox(panel);
	m_Q_origin_bcm[2] = new QDoubleSpinBox(panel);
	m_Q_dir1_bcm[0] = new QDoubleSpinBox(panel);
	m_Q_dir1_bcm[1] = new QDoubleSpinBox(panel);
	m_Q_dir1_bcm[2] = new QDoubleSpinBox(panel);
	m_Q_dir2_bcm[0] = new QDoubleSpinBox(panel);
	m_Q_dir2_bcm[1] = new QDoubleSpinBox(panel);
	m_Q_dir2_bcm[2] = new QDoubleSpinBox(panel);
	m_num_Q_bcm[0] = new QSpinBox(panel);
	m_num_Q_bcm[1] = new QSpinBox(panel);
	m_num_Q_bcm[0]->setToolTip("Number of grid points along the first momentum axis.");
	m_num_Q_bcm[1]->setToolTip("Number of grid points along the second momentum axis.");

	static const char* hklPrefix[] = { "h = ", "k = ","l = ", };
	for(int i = 0; i < 3; ++i)
	{
		m_Q_origin_bcm[i]->setDecimals(4);
		m_Q_origin_bcm[i]->setMinimum(-99.9999);
		m_Q_origin_bcm[i]->setMaximum(+99.9999);
		m_Q_origin_bcm[i]->setSingleStep(0.01);
		m_Q_origin_bcm[i]->setValue(0.);
		m_Q_origin_bcm[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_origin_bcm[i]->setPrefix(hklPrefix[i]);
		m_Q_origin_bcm[i]->setToolTip("Starting momentum transfer.");

		m_Q_dir1_bcm[i]->setDecimals(4);
		m_Q_dir1_bcm[i]->setMinimum(-99.9999);
		m_Q_dir1_bcm[i]->setMaximum(+99.9999);
		m_Q_dir1_bcm[i]->setSingleStep(0.01);
		m_Q_dir1_bcm[i]->setValue(i == 0 ? 1. : 0.);
		m_Q_dir1_bcm[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_dir1_bcm[i]->setPrefix(hklPrefix[i]);
		m_Q_dir1_bcm[i]->setToolTip("Direction of momentum transfer along the first axis.");

		m_Q_dir2_bcm[i]->setDecimals(4);
		m_Q_dir2_bcm[i]->setMinimum(-99.9999);
		m_Q_dir2_bcm[i]->setMaximum(+99.9999);
		m_Q_dir2_bcm[i]->setSingleStep(0.01);
		m_Q_dir2_bcm[i]->setValue(i == 1 ? 1. : 0.);
		m_Q_dir2_bcm[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_dir2_bcm[i]->setPrefix(hklPrefix[i]);
		m_Q_dir2_bcm[i]->setToolTip("Direction of momentum transfer along the second axis.");
	}

	for(int i = 0; i < 2; ++i)
	{
		m_num_Q_bcm[i]->setMinimum(2);
		m_num_Q_bcm[i]->setMaximum(9999);
		m_num_Q_bcm[i]->setSingleStep(1);
		m_num_Q_bcm[i]->setValue(64);
	}

	// main dispersion button
	QPushButton *btnMainQ = new QPushButton("From Main Q", panel);
	btnMainQ->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Preferred);
	btnMainQ->setToolTip("Set the Q origin and directions from the dispersion in the main window.");

	m_band_bcm = new QSpinBox(panel);
	m_band_bcm->setMinimum(1);
	m_band_bcm->setMaximum(999);
	m_band_bcm->setValue(0);
	//m_band_bcm->setPrefix("band = ");
	m_band_bcm->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_band_bcm->setToolTip("Currently selected magnon band index.");

	m_only_pos_E_bcm = new QCheckBox("E ≥ 0", panel);
	m_only_pos_E_bcm->setChecked(false);
	m_only_pos_E_bcm->setToolTip("Ignore magnon annihilation.");

	m_band_E_bcm = new QLabel("<E> = 0 meV", panel);
	m_band_E_bcm->setToolTip("Mean energy of the current magnon band.");

	// minimum cutoff for filtering numerical artefacts in berry curvature
	m_B_filter_min_enable_bcm = new QCheckBox("Minimum B:", panel);
	m_B_filter_min_enable_bcm->setChecked(false);
	m_B_filter_min_enable_bcm->setToolTip("Enable minimum cutoff Berry curvature for filtering numerical artefacts.");

	m_B_filter_min_bcm = new QDoubleSpinBox(panel);
	m_B_filter_min_bcm->setDecimals(4);
	m_B_filter_min_bcm->setMinimum(-999999.9999);
	m_B_filter_min_bcm->setMaximum(999999.9999);
	m_B_filter_min_bcm->setSingleStep(1.);
	m_B_filter_min_bcm->setValue(-100.);
	m_B_filter_min_bcm->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_B_filter_min_bcm->setToolTip("Minimum cutoff Berry curvature for filtering numerical artefacts.");

	// maximum cutoff for filtering numerical artefacts in berry curvature
	m_B_filter_max_enable_bcm = new QCheckBox("Maximum B:", panel);
	m_B_filter_max_enable_bcm->setChecked(false);
	m_B_filter_max_enable_bcm->setToolTip("Enable maximum cutoff Berry curvature for filtering numerical artefacts.");

	m_B_filter_max_bcm = new QDoubleSpinBox(panel);
	m_B_filter_max_bcm->setDecimals(4);
	m_B_filter_max_bcm->setMinimum(-999999.9999);
	m_B_filter_max_bcm->setMaximum(999999.9999);
	m_B_filter_max_bcm->setSingleStep(1.);
	m_B_filter_max_bcm->setValue(100.);
	m_B_filter_max_bcm->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_B_filter_max_bcm->setToolTip("Maximum cutoff Berry curvature for filtering numerical artefacts.");

	/*// minimum cutoff for filtering S(Q, E)
	m_S_filter_enable_bcm = new QCheckBox("Minimum S(Q, E):", panel);
	m_S_filter_enable_bcm->setChecked(false);
	m_S_filter_enable_bcm->setToolTip("Enable minimum S(Q, E).");

	m_S_filter_bcm = new QDoubleSpinBox(panel);
	m_S_filter_bcm->setDecimals(5);
	m_S_filter_bcm->setMinimum(0.);
	m_S_filter_bcm->setMaximum(9999.99999);
	m_S_filter_bcm->setSingleStep(0.01);
	m_S_filter_bcm->setValue(0.01);
	m_S_filter_bcm->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_S_filter_bcm->setToolTip("Minimum S(Q, E) to keep.");*/

	// progress bar
	m_progress_bcm = new QProgressBar(panel);
	m_progress_bcm->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);

	// start/stop button
	m_btnStartStop_bcm = new QPushButton("Calculate", panel);
	m_btnStartStop_bcm->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Preferred);

	int y = 0;
	QGridLayout *grid = new QGridLayout(panel);
	grid->setSpacing(4);
	grid->setContentsMargins(6, 6, 6, 6);
	grid->addWidget(m_plot_bcm, y++, 0, 1, 4);
	grid->addWidget(new QLabel("Q Origin (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_origin_bcm[0], y, 1, 1, 1);
	grid->addWidget(m_Q_origin_bcm[1], y, 2, 1, 1);
	grid->addWidget(m_Q_origin_bcm[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Direction 1 (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_dir1_bcm[0], y, 1, 1, 1);
	grid->addWidget(m_Q_dir1_bcm[1], y, 2, 1, 1);
	grid->addWidget(m_Q_dir1_bcm[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Direction 2 (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_dir2_bcm[0], y, 1, 1, 1);
	grid->addWidget(m_Q_dir2_bcm[1], y, 2, 1, 1);
	grid->addWidget(m_Q_dir2_bcm[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Grid Points:", this), y, 0, 1, 1);
	grid->addWidget(m_num_Q_bcm[0], y, 1, 1, 1);
	grid->addWidget(m_num_Q_bcm[1], y, 2, 1, 1);
	grid->addWidget(btnMainQ, y++, 3, 1, 1);
	grid->addWidget(new QLabel("Band Index:", this), y, 0, 1, 1);
	grid->addWidget(m_band_bcm, y, 1, 1, 1);
	grid->addWidget(m_only_pos_E_bcm, y, 2, 1, 1);
	grid->addWidget(m_band_E_bcm, y++, 3, 1, 1);
	grid->addWidget(m_B_filter_min_enable_bcm, y, 0, 1, 1);
	grid->addWidget(m_B_filter_min_bcm, y, 1, 1, 1);
	grid->addWidget(m_B_filter_max_enable_bcm, y, 2, 1, 1);
	grid->addWidget(m_B_filter_max_bcm, y++, 3, 1, 1);
	//grid->addWidget(m_S_filter_enable_bcm, y, 2, 1, 1);
	//grid->addWidget(m_S_filter_bcm, y++, 3, 1, 1);
	grid->addWidget(m_progress_bcm, y, 0, 1, 3);
	grid->addWidget(m_btnStartStop_bcm, y++, 3, 1, 1);

	// calculation
	connect(m_btnStartStop_bcm, &QAbstractButton::clicked, [this]()
	{
		// behaves as start or stop button?
		if(m_calcEnabled_bcm)
			CalculateBerryCurvatureMap();
		else
			m_stopRequested_bcm = true;
	});
	
	connect(btnMainQ, &QAbstractButton::clicked, this, &TopologyDlg::MapQFromMainQ);
	connect(m_B_filter_min_enable_bcm, &QCheckBox::toggled, m_B_filter_min_bcm, &QDoubleSpinBox::setEnabled);
	connect(m_B_filter_min_enable_bcm, &QCheckBox::toggled, [this]() { RescaleBerryCurvatureMapColour(); });
	connect(m_B_filter_min_bcm, static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
		[this]() { RescaleBerryCurvatureMapColour(); });
	connect(m_B_filter_max_enable_bcm, &QCheckBox::toggled, m_B_filter_max_bcm, &QDoubleSpinBox::setEnabled);
	connect(m_B_filter_max_enable_bcm, &QCheckBox::toggled, [this]() { RescaleBerryCurvatureMapColour(); });
	connect(m_B_filter_max_bcm, static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
		[this]() { RescaleBerryCurvatureMapColour(); });
	//connect(m_only_pos_E_bcm, &QCheckBox::toggled, [this]() { CalculateBerryCurvatureMap(); });
	//connect(m_S_filter_enable_bcm, &QCheckBox::toggled, m_S_filter_bcm, &QDoubleSpinBox::setEnabled);
	//connect(m_S_filter_bc, static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
	//	[this]() { RescaleBerryCurvatureMapColour(); });
	connect(m_plot_bcm, &QCustomPlot::mouseMove, this, &TopologyDlg::BerryCurvatureMapPlotMouseMove);
	connect(m_plot_bcm, &QCustomPlot::mousePress, this, &TopologyDlg::BerryCurvatureMapPlotMousePress);
	connect(m_imag_bcm, &QAction::toggled, [this]() { PlotBerryCurvatureMap(); });
	connect(acRescalePlot, &QAction::triggered, [this]() { RescaleBerryCurvatureMapPlot(); } );
	connect(acSaveFigure, &QAction::triggered, this, &TopologyDlg::SaveBerryCurvatureMapPlotFigure);
	connect(acSaveData, &QAction::triggered, this, &TopologyDlg::SaveBerryCurvatureMapData);
	connect(m_band_bcm, static_cast<void (QSpinBox::*)(int)>(&QSpinBox::valueChanged),
		this, &TopologyDlg::PlotBerryCurvatureMap);
	connect(acSetStart, &QAction::triggered, [this]()
	{
		m_Q_start_bc[0]->setValue(m_Q_cursor_bcm[0]);
		m_Q_start_bc[1]->setValue(m_Q_cursor_bcm[1]);
		m_Q_start_bc[2]->setValue(m_Q_cursor_bcm[2]);
	});
	connect(acSetEnd, &QAction::triggered, [this]()
	{
		m_Q_end_bc[0]->setValue(m_Q_cursor_bcm[0]);
		m_Q_end_bc[1]->setValue(m_Q_cursor_bcm[1]);
		m_Q_end_bc[2]->setValue(m_Q_cursor_bcm[2]);
	});
	connect(acUseLog, &QAction::toggled, [this](bool checked)
	{
		for(int cb_idx : { 0, 1 })
		{
			QSharedPointer<QCPAxisTicker> ticker;
			if(checked)
				ticker.reset(new QCPAxisTickerLog());
			else
				ticker.reset(new QCPAxisTicker());

			m_plot_colour_bcm[cb_idx]->setDataScaleType(checked ? QCPAxis::stLogarithmic : QCPAxis::stLinear);
			m_plot_colour_bcm[cb_idx]->axis()->setTicker(ticker);
		}

		RescaleBerryCurvatureMapColour();
	});

	m_B_filter_min_bcm->setEnabled(m_B_filter_min_enable_bcm->isChecked());
	m_B_filter_max_bcm->setEnabled(m_B_filter_max_enable_bcm->isChecked());
	//m_S_filter_bcm->setEnabled(m_S_filter_enable_bcm->isChecked());
	EnableBerryCurvatureMapCalculation();

	return panel;
}



/**
 * set the Q position and directions from the main window's Q start and end points
 */
void TopologyDlg::MapQFromMainQ()
{
	if(m_Qstart.size() < 3 || m_Qend.size() < 3 || !m_dyn)
		return;

	const t_mat33_real& xtalB = m_dyn->GetCrystalBTrafo();
	const t_vec3_real* plane = m_dyn->GetScatteringPlane();
	if(!plane)
		return;

	// direction 1 is from the start to the end point
	t_vec3_real Qdir1 = m_Qend - m_Qstart;
	// direction 2 is perpendicular to direction 1 inside the scattering plane
	t_vec3_real Qdir2 = tl2::cross(xtalB, plane[2], Qdir1);

	for(int i = 0; i < 3; ++i)
	{
		m_Q_origin_bcm[i]->setValue(m_Qstart[i]);
		m_Q_dir1_bcm[i]->setValue(Qdir1[i]);
		m_Q_dir2_bcm[i]->setValue(Qdir2[i]);
	}
}



/**
 * get the Q origin and direction vectors
 */
std::tuple<t_vec3_real, t_vec3_real, t_vec3_real> TopologyDlg::GetMapQVectors() const
{
	t_vec3_real Q_origin = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_origin_bcm[0]->value(),
		(t_real)m_Q_origin_bcm[1]->value(),
		(t_real)m_Q_origin_bcm[2]->value(),
	});

	t_vec3_real Q_dir_1 = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_dir1_bcm[0]->value(),
		(t_real)m_Q_dir1_bcm[1]->value(),
		(t_real)m_Q_dir1_bcm[2]->value(),
	});

	t_vec3_real Q_dir_2 = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_dir2_bcm[0]->value(),
		(t_real)m_Q_dir2_bcm[1]->value(),
		(t_real)m_Q_dir2_bcm[2]->value(),
	});

	return std::make_tuple(std::move(Q_origin), std::move(Q_dir_1), std::move(Q_dir_2));
}



/**
 * converts array indices to Q position
 */
template<class t_vec3_real, class t_size = std::size_t>
static t_vec3_real get_map_Q_from_indices(t_size idx1, t_size idx2,
	const t_vec3_real& Q_origin, const t_vec3_real& Q_dir_1, const t_vec3_real& Q_dir_2,
	t_size Q_count_1, t_size Q_count_2, bool centre_Q = true)
{
	t_vec3_real Q_step_1 = Q_dir_1 / t_real(Q_count_1 /*- 1*/);
	t_vec3_real Q_step_2 = Q_dir_2 / t_real(Q_count_2 /*- 1*/);

	t_real idx1_real = t_real(idx1);
	t_real idx2_real = t_real(idx2);

	if(centre_Q)
	{
		idx1_real += t_real(0.5);
		idx2_real += t_real(0.5);
	}

	return Q_origin + Q_step_1*idx1_real + Q_step_2*idx2_real;
}



/**
 * converts array indices to Q position
 */
t_vec3_real TopologyDlg::GetMapQFromIndices(t_size idx1, t_size idx2, bool centre_Q) const
{
	t_size Q_count_1 = m_num_Q_bcm[0]->value();
	t_size Q_count_2 = m_num_Q_bcm[1]->value();

	// get coordinates
	auto [Q_origin, Q_dir_1, Q_dir_2] = GetMapQVectors();

	return get_map_Q_from_indices<t_vec3_real>(idx1, idx2,
		Q_origin, Q_dir_1, Q_dir_2, Q_count_1, Q_count_2, centre_Q);
}



/**
 * toggle between "calculate" and "stop" button
 */
void TopologyDlg::EnableBerryCurvatureMapCalculation(bool enable)
{
	m_calcEnabled_bcm = enable;

	if(enable)
	{
		m_btnStartStop_bcm->setText("Calculate");
		m_btnStartStop_bcm->setToolTip("Start calculation.");
		if(g_use_icons)
			m_btnStartStop_bcm->setIcon(QIcon::fromTheme("media-playback-start"));
	}
	else
	{
		m_btnStartStop_bcm->setText("Stop");
		m_btnStartStop_bcm->setToolTip("Stop running calculation.");
		if(g_use_icons)
			m_btnStartStop_bcm->setIcon(QIcon::fromTheme("media-playback-stop"));
	}
}



/**
 * calculate the berry curvature
 */
void TopologyDlg::CalculateBerryCurvatureMap()
{
	if(!m_dyn)
		return;

	BOOST_SCOPE_EXIT(this_)
	{
		this_->EnableBerryCurvatureMapCalculation(true);
	} BOOST_SCOPE_EXIT_END
	EnableBerryCurvatureMapCalculation(false);

	ClearBerryCurvatureMapPlot(false);

	// get settings
	t_size Q_count_1 = m_num_Q_bcm[0]->value();
	t_size Q_count_2 = m_num_Q_bcm[1]->value();
	bool only_creation = m_only_pos_E_bcm->isChecked();
	bool centre_Q = true;

	// calculate berry curvature
	t_magdyn dyn = *m_dyn;
	dyn.SetUniteDegenerateEnergies(false);

	// tread pool and mutex to protect the data vectors
	asio::thread_pool pool{g_num_threads};
	std::mutex mtx;

	m_stopRequested_bcm = false;
	m_progress_bcm->setMinimum(0);
	m_progress_bcm->setMaximum(Q_count_1*Q_count_2);
	m_progress_bcm->setValue(0);
	m_status->setText(QString("Starting calculation using %1 threads.").arg(g_num_threads));

	tl2::Stopwatch<t_real> stopwatch;
	stopwatch.start();

	// create calculation tasks
	using t_task = std::packaged_task<void()>;
	using t_taskptr = std::shared_ptr<t_task>;
	std::vector<t_taskptr> tasks;
	tasks.reserve(Q_count_1*Q_count_2);

	t_size expected_bands = dyn.GetMagneticSitesCount();
	if(!only_creation)
		expected_bands *= 2;
	if(dyn.IsIncommensurate())
		expected_bands *= std::ranges::count(dyn.GetCalcHamiltonian(), true);
	m_band_bcm->setMaximum(expected_bands);
	if(expected_bands < 1)
	{
		ShowError(QString("No Hamiltonians selected.").toStdString().c_str());
		return;
	}

	m_data_bcm.clear();
	m_data_bcm.resize(Q_count_1*Q_count_2);
	m_mean_E_bcm = tl2::zero<t_vec_real>(expected_bands);
	m_flux_bcm = tl2::zero<t_vec>(expected_bands);
	m_chern_bcm = tl2::zero<t_vec>(expected_bands);
	m_chern_groups_bcm.clear();

	auto [Q_origin, Q_dir_1, Q_dir_2] = GetMapQVectors();
	t_vec3_real Q_step_1 = Q_dir_1 / t_real(Q_count_1 /*- 1*/);
	t_vec3_real Q_step_2 = Q_dir_2 / t_real(Q_count_2 /*- 1*/);

	m_num_bz_bcm = tl2::count_bz<t_vec3_real>(Q_dir_1 /*- Q_origin*/, Q_dir_2 /*- Q_origin*/, g_eps);

	for(t_size Q_idx_1 = 0; Q_idx_1 < Q_count_1; ++Q_idx_1)
	for(t_size Q_idx_2 = 0; Q_idx_2 < Q_count_2; ++Q_idx_2)
	{
		auto task = [this, &mtx, &dyn, Q_idx_1, Q_idx_2, Q_count_1, Q_count_2,
			&Q_origin, &Q_dir_1, &Q_dir_2, &Q_step_1, &Q_step_2, only_creation, centre_Q]()
		{
			// calculate the berry curvature at the given Q point
			const t_vec3_real Q = get_map_Q_from_indices<t_vec3_real>(
			  Q_idx_1, Q_idx_2, Q_origin, Q_dir_1, Q_dir_2, Q_count_1, Q_count_2, centre_Q);

			auto [curvatures, S, flux_partial] = dyn.CalcBerryCurvatures(Q, Q_step_1, Q_step_2);
			if(only_creation)
			{
				const t_size num_bands = S.E_and_S.size();
				t_vec curvatures_new = tl2::zero<t_vec>(num_bands / 2);
				t_vec flux_new = tl2::zero<t_vec>(num_bands / 2);

				for(t_size idx = 0; idx < num_bands/2; ++idx)
				{
					curvatures_new[idx] = curvatures[idx];
					flux_new[idx] = flux_partial[idx];
				}

				curvatures = std::move(curvatures_new);
				flux_partial = std::move(flux_new);
			}

			/*bool on_border = (Q_idx_1 == Q_count_1 - 1 || Q_idx_2 == Q_count_2 - 1)
				&& (m_num_bz_bcm > 0);
			if(on_border)
			{
				auto [curvatures_border, S_border, flux_partial_border] = dyn.CalcBerryCurvatures(Q,
					Q_idx_1 == Q_count_1 - 1 ? -Q_step_1*t_real(Q_count_1 - 1) : Q_step_1,
					Q_idx_2 == Q_count_2 - 1 ? -Q_step_2*t_real(Q_count_2 - 1) : Q_step_2);

				std::lock_guard<std::mutex> _lck{mtx};
				if(m_flux_bcm.size() == flux_partial_border.size())
					m_flux_bcm += flux_partial_border;
			}*/

			std::lock_guard<std::mutex> _lck{mtx};
			if(/*!on_border &&*/ m_flux_bcm.size() == flux_partial.size())
				m_flux_bcm += flux_partial;
			m_data_bcm[Q_idx_2*Q_count_1 + Q_idx_1] = std::move(curvatures);

			for(t_size idx = 0; idx < m_mean_E_bcm.size(); ++idx)
				m_mean_E_bcm[idx] += S.E_and_S[idx].E;
		};  // taks

		t_taskptr taskptr = std::make_shared<t_task>(task);
		tasks.push_back(taskptr);
		asio::post(pool, [taskptr]() { (*taskptr)(); });
	}

	m_status->setText(QString("Calculating in %1 threads...").arg(g_num_threads));

	tl2::Stopwatch<t_real> timer;
	timer.start();

	// get results from tasks
	for(t_size task_idx = 0; task_idx < tasks.size(); ++task_idx)
	{
		t_taskptr task = tasks[task_idx];

		// process events to see if the stop button was clicked
		// only do this for a fraction of the points to avoid gui overhead
		timer.stop();
		bool process_evts = timer.GetDur()*1000. > g_stop_check_millisecs;
		//bool process_evts = (task_idx % std::max<t_size>(tasks.size() / g_stop_check_fraction, 1) == 0);
		if(process_evts)
		{
			timer.start();
			qApp->processEvents();
		}

		if(m_stopRequested_bcm)
		{
			pool.stop();
			break;
		}

		task->get_future().get();

		if(process_evts || task_idx + 1 == tasks.size())
			m_progress_bcm->setValue(task_idx + 1);
	}

	pool.join();
	m_mean_E_bcm /= t_real(Q_count_1 * Q_count_2);

	if(!m_stopRequested_bcm && m_num_bz_bcm)
	{
		// calculate chern numbers for the magnon bands
		m_chern_bcm = dyn.CalcChernNumbers(
			Q_origin, Q_dir_1, Q_dir_2,  // path
			Q_count_1, Q_count_2,        // dims
			&m_chern_groups_bcm);
	}

	stopwatch.stop();

	// show elapsed time
	std::ostringstream ostrMsg;
	ostrMsg.precision(g_prec_gui);
	ostrMsg << "Calculation";
	if(m_stopRequested_bcm)
		ostrMsg << " stopped ";
	else
		ostrMsg << " finished ";
	ostrMsg << "after " << stopwatch.GetDur() << " s.";
	m_status->setText(ostrMsg.str().c_str());

	PlotBerryCurvatureMap();
}



/**
 * clears the berry curature map
 */
void TopologyDlg::ClearBerryCurvatureMapPlot(bool replot)
{
	if(!m_plot_bcm)
		return;

	m_plot_map_bcm[0]->data()->setSize(0, 0);
	m_plot_map_bcm[1]->data()->setSize(0, 0);

	if(replot)
		m_plot_bcm->replot();
}



/**
 * rescale plot axes to fit the content
 */
void TopologyDlg::RescaleBerryCurvatureMapPlot(bool replot)
{
	if(!m_plot_bcm)
		return;

	m_plot_bcm->rescaleAxes();

	RescaleBerryCurvatureMapColour(false);

	if(replot)
		m_plot_bcm->replot();
}



/**
 * rescale plot colour bars
 */
void TopologyDlg::RescaleBerryCurvatureMapColour(bool replot)
{
	if(!m_plot_bcm)
		return;

	t_real max = std::max(-m_min_bcm, m_max_bcm);
	if(max < g_eps)
		max = 1.;
	t_real min = -max;

	if(m_B_filter_min_enable_bcm->isChecked())
		min = m_B_filter_min_bcm->value();
	if(m_B_filter_max_enable_bcm->isChecked())
		max = m_B_filter_max_bcm->value();
	if(min > max)
		std::swap(min, max);

	if(m_plot_colour_layout_bcm->hasElement(1, 0))
		m_plot_colour_layout_bcm->takeAt(m_plot_colour_layout_bcm->rowColToIndex(1, 0));
	if(m_plot_colour_layout_bcm->hasElement(0, 0))
		m_plot_colour_layout_bcm->takeAt(m_plot_colour_layout_bcm->rowColToIndex(0, 0));

	for(int cb_idx : { 0, 1 })
	{
		t_real range_min, range_max;
		if(cb_idx == 0)
		{
			range_min = std::max(0., min);
			range_max = std::max(0., max);
		}
		else
		{
			range_min = std::min(0., min);
			range_max = std::min(0., max);
		}

		QCPRange range{ range_min, range_max };

		m_plot_map_bcm[cb_idx]->setVisible(range.size() > 0.);
		m_plot_colour_bcm[cb_idx]->setVisible(range.size() > 0.);
		if(range.size() > 0.)
		{
			m_plot_colour_bcm[cb_idx]->setDataRange(range);
			m_plot_colour_layout_bcm->addElement(cb_idx, 0, m_plot_colour_bcm[cb_idx]);
		}
	}

	m_plot_colour_layout_bcm->simplify();
	if(replot)
		m_plot_bcm->replot();
}



void TopologyDlg::PlotBerryCurvatureMap()
{
	if(!m_plot_bcm)
		return;

	ClearBerryCurvatureMapPlot(false);

	const bool show_imag = m_imag_bcm->isChecked();
	const t_size Q_count_1 = m_num_Q_bcm[0]->value();
	const t_size Q_count_2 = m_num_Q_bcm[1]->value();
	const t_size band = m_band_bcm->value() - 1;

	if(band < m_mean_E_bcm.size())
		m_band_E_bcm->setText(QString("<E> = %1 meV").arg(m_mean_E_bcm[band], 0, 'g', g_prec_gui));
	else
		m_band_E_bcm->setText("Invalid band.");

	m_plot_map_bcm[0]->data()->setSize((int)Q_count_1, (int)Q_count_2);
	m_plot_map_bcm[0]->data()->setRange(QCPRange{ 0., 1. }, QCPRange{ 0., 1. });
	m_plot_map_bcm[1]->data()->setSize((int)Q_count_1, (int)Q_count_2);
	m_plot_map_bcm[1]->data()->setRange(QCPRange{ 0., 1. }, QCPRange{ 0., 1. });

	m_min_bcm = m_max_bcm = 0.;
	bool stop = false;
	for(t_size Qidx1 = 0; Qidx1 < Q_count_1; ++Qidx1)
	{
		for(t_size Qidx2 = 0; Qidx2 < Q_count_2; ++Qidx2)
		{
			t_size data_idx = Qidx2*Q_count_1 + Qidx1;
			if(data_idx >= m_data_bcm.size())
			{
				stop = true;
				break;
			}

			const t_vec& curvature = m_data_bcm[data_idx];
			t_real data = 0.;
			if(band < curvature.size())
				data = show_imag ? curvature[band].imag() : curvature[band].real();
			tl2::set_eps_0(data, g_eps);

			m_plot_map_bcm[0]->data()->setCell((int)Qidx1, (int)Qidx2,
				data > 0. ? data : std::numeric_limits<t_real>::min());
			m_plot_map_bcm[1]->data()->setCell((int)Qidx1, (int)Qidx2,
				data < 0. ? data : std::numeric_limits<t_real>::quiet_NaN());

			m_min_bcm = std::min(m_min_bcm, data);
			m_max_bcm = std::max(m_max_bcm, data);
		}

		if(stop)
			break;
	}

	//std::cout << "min_bc = " << m_min_bcm << ", max_bc = " << m_max_bcm << std::endl;
	RescaleBerryCurvatureMapPlot();
	BerryCurvatureMapPlotMouseMove(nullptr);  // update status message
}



/**
 * save plot as image file
 */
void TopologyDlg::SaveBerryCurvatureMapPlotFigure()
{
	if(!m_plot_bcm)
		return;

	QString dirLast;
	if(m_sett)
		dirLast = m_sett->value("topology/dir", "").toString();
	QString filename = QFileDialog::getSaveFileName(
		this, "Save Figure", dirLast, "PDF Files (*.pdf)");
	if(filename == "")
		return;
	if(m_sett)
		m_sett->setValue("topology/dir", QFileInfo(filename).path());

	if(!m_plot_bcm->savePdf(filename))
		ShowError(QString("Could not save figure to file \"%1\".").arg(filename).toStdString().c_str());
}



/**
 * save plot as data file
 */
void TopologyDlg::SaveBerryCurvatureMapData()
{
	if(m_data_bcm.size() == 0)
		return;

	QString dirLast;
	if(m_sett)
		dirLast = m_sett->value("topology/dir", "").toString();
	QString filename = QFileDialog::getSaveFileName(
		this, "Save Data", dirLast, "Data Files (*.dat)");
	if(filename == "")
		return;
	if(m_sett)
		m_sett->setValue("topology/dir", QFileInfo(filename).path());

	std::ofstream ofstr(filename.toStdString());
	if(!ofstr)
	{
		ShowError(QString("Could not save data to file \"%1\".").arg(filename).toStdString().c_str());
		return;
	}

	ofstr.precision(g_prec);
	int field_len = g_prec * 2.5;

	// write meta header
	const char* user = std::getenv("USER");
	if(!user)
		user = "";

	auto [Q_origin, Q_dir_1, Q_dir_2] = GetMapQVectors();

	ofstr << "#\n"
		<< "# Created by Magpie " << MAGPIE_VER << "\n"
		<< "# Author: Tobias Weber\n"
		<< "# URL: https://github.com/ILLGrenoble/magpie\n"
		<< "# DOI: https://doi.org/10.5281/zenodo.16180814\n"
		<< "# User: " << user << "\n"
		<< "# Date: " << tl2::epoch_to_str<t_real>(tl2::epoch<t_real>()) << "\n"
		<< "# Q_origin: " << Q_origin[0] << " " << Q_origin[1] << " " << Q_origin[2] << "\n"
		<< "# Q_dir_1: " << Q_dir_1[0] << " " << Q_dir_1[1] << " " << Q_dir_1[2] << "\n"
		<< "# Q_dir_2: " << Q_dir_2[0] << " " << Q_dir_2[1] << " " << Q_dir_2[2] << "\n"
		<< "# command: gnuplot -p -e \"plot \\\"" << QFileInfo(filename).fileName().toStdString() << "\\\" matrix with image\"\n"
		<< "#\n\n";

	const bool show_imag = m_imag_bcm->isChecked();
	const t_size Q_count_1 = m_num_Q_bcm[0]->value();
	const t_size Q_count_2 = m_num_Q_bcm[1]->value();
	const t_size band = m_band_bcm->value() - 1;

	// write data
	bool stop = false;
	for(t_size Qidx1 = 0; Qidx1 < Q_count_1; ++Qidx1)
	{
		for(t_size Qidx2 = 0; Qidx2 < Q_count_2; ++Qidx2)
		{
			t_size data_idx = Qidx2*Q_count_1 + Qidx1;
			if(data_idx >= m_data_bcm.size())
			{
				stop = true;
				break;
			}

			const t_vec& curvature = m_data_bcm[data_idx];
			t_real data = 0.;
			if(band < curvature.size())
				data = show_imag ? curvature[band].imag() : curvature[band].real();

			ofstr << std::setw(field_len) << std::left << data << " ";
		}

		ofstr << "\n";
		if(stop)
			break;
	}

	ofstr.flush();
}



/**
 * show current cursor coordinates
 */
void TopologyDlg::BerryCurvatureMapPlotMouseMove(QMouseEvent* evt)
{
	if(!m_status)
		return;

	t_cplx B = 0.;
	const t_size band = m_band_bcm->value() - 1;

	if(evt)
	{
		const t_real Q1 = m_plot_bcm->xAxis->pixelToCoord(evt->pos().x());
		const t_real Q2 = m_plot_bcm->yAxis->pixelToCoord(evt->pos().y());

		const t_size Q1_count = m_num_Q_bcm[0]->value();
		const t_size Q2_count = m_num_Q_bcm[1]->value();

		// the Qs just use a 0..1 range
		const t_size Q1_idx = t_size(Q1 * t_real(Q1_count));
		const t_size Q2_idx = t_size(Q2 * t_real(Q2_count));

		const t_size idx = Q2_idx*Q1_count + Q1_idx;
		if(idx < m_data_bcm.size() && band < m_data_bcm[idx].size())
		{
			B = m_data_bcm[idx][band];
			tl2::set_eps_0(B, g_eps);
		}

		auto [Q_origin, Q_dir_1, Q_dir_2] = GetMapQVectors();	
		m_Q_cursor_bcm = Q_origin + Q_dir_1*Q1 + Q_dir_2*Q2;
	}

	std::optional<t_real> flux, chern;
	if(band < m_flux_bcm.size())
	{
		flux = m_flux_bcm[band].real();
		tl2::set_eps_0(*flux, g_eps);
	}
	if(band < m_chern_bcm.size())
	{
		chern = m_chern_bcm[band].real();
		tl2::set_eps_0(*chern, g_eps);
	}

	QString status("Q = (%1, %2, %3) rlu, B = (%4, %5).");
	status = status
		.arg(m_Q_cursor_bcm[0], 0, 'g', g_prec_gui)
		.arg(m_Q_cursor_bcm[1], 0, 'g', g_prec_gui)
		.arg(m_Q_cursor_bcm[2], 0, 'g', g_prec_gui)
		.arg(B.real(), 0, 'g', g_prec_gui)
		.arg(B.imag(), 0, 'g', g_prec_gui);

	// berry flux
	if(flux)
		status += QString(" Berry Flux = %1.").arg(*flux, 0, 'g', g_prec_gui);

	// chern number if the region spans full brillouin zones
	if(chern && m_num_bz_bcm)
	{
		t_real ch = *chern / t_real(m_num_bz_bcm);
		status += QString(" Chern = %1").arg(ch, 0, 'g', g_prec_gui);

		if(band < m_chern_groups_bcm.size())
		{
			auto [ group_beg, group_end ] = std::ranges::equal_range(m_chern_groups_bcm, m_chern_groups_bcm[band]);
			if(std::ranges::distance(group_beg, group_end) > 1)
			{
				status += QString(" (Bands %1 to %2)")
					.arg(group_beg - m_chern_groups_bcm.begin() + 1)
					.arg(group_end - m_chern_groups_bcm.begin());
			}
		}

		status += ".";
	}

	m_status->setText(status);
}



/**
 * show plot context menu
 */
void TopologyDlg::BerryCurvatureMapPlotMousePress(QMouseEvent* evt)
{
	// show context menu
	if(evt->buttons() & Qt::RightButton)
	{
		if(!m_menuPlot_bcm)
			return;
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
		QPoint pos = evt->globalPos();
#else
		QPoint pos = evt->globalPosition().toPoint();
#endif
		m_menuPlot_bcm->popup(pos);
		evt->accept();
	}
}
// ============================================================================
