/**
 * magnetic dynamics -- thermal hall conductivity
 * @author Tobias Weber <tweber@ill.fr>
 * @date December 2026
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
// calculate thermal hall conductivity
// ============================================================================

/**
 * create the panel for the thermal hall conductivity tab
 */
QWidget* TopologyDlg::CreateThermalHallConductivityPanel()
{
	QWidget *panel = new QWidget(this);

	// plotter
	m_plot_th = new QCustomPlot(panel);
	m_plot_th->setFont(font());
	m_plot_th->xAxis->setLabel("Temperature T (K)");
	m_plot_th->yAxis->setLabel("Thermal Hall Conductivity κ (W/K)");
	m_plot_th->setInteraction(QCP::iRangeDrag, true);
	m_plot_th->setInteraction(QCP::iRangeZoom, true);
	m_plot_th->setSelectionRectMode(QCP::srmZoom);
	m_plot_th->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Expanding});

	// context menu for plotter
	m_menuPlot_th = new QMenu("Plotter", panel);
	QAction *acRescalePlot = new QAction("Rescale Axes", m_menuPlot_th);
	QAction *acUseLog = new QAction("Logarithmic", m_menuPlot_th);
	QAction *acSaveFigure = new QAction("Save Figure...", m_menuPlot_th);
	QAction *acSaveData = new QAction("Save Data...", m_menuPlot_th);

	acUseLog->setCheckable(true);
	acUseLog->setChecked(false);

	if(g_use_icons)
	{
		acSaveFigure->setIcon(QIcon::fromTheme("image-x-generic"));
		acSaveData->setIcon(QIcon::fromTheme("text-x-generic"));
	}

	m_menuPlot_th->addAction(acRescalePlot);
	m_menuPlot_th->addAction(acUseLog);
	m_menuPlot_th->addSeparator();
	m_menuPlot_th->addAction(acSaveFigure);
	m_menuPlot_th->addAction(acSaveData);

	m_Q_origin_th[0] = new QDoubleSpinBox(panel);
	m_Q_origin_th[1] = new QDoubleSpinBox(panel);
	m_Q_origin_th[2] = new QDoubleSpinBox(panel);
	m_Q_dir1_th[0] = new QDoubleSpinBox(panel);
	m_Q_dir1_th[1] = new QDoubleSpinBox(panel);
	m_Q_dir1_th[2] = new QDoubleSpinBox(panel);
	m_Q_dir2_th[0] = new QDoubleSpinBox(panel);
	m_Q_dir2_th[1] = new QDoubleSpinBox(panel);
	m_Q_dir2_th[2] = new QDoubleSpinBox(panel);
	m_num_Q_th[0] = new QSpinBox(panel);
	m_num_Q_th[1] = new QSpinBox(panel);
	m_num_Q_th[0]->setToolTip("Number of grid points along the first momentum axis.");
	m_num_Q_th[1]->setToolTip("Number of grid points along the second momentum axis.");

	static const char* hklPrefix[] = { "h = ", "k = ", "l = ", };
	for(int i = 0; i < 3; ++i)
	{
		m_Q_origin_th[i]->setDecimals(4);
		m_Q_origin_th[i]->setMinimum(-99.9999);
		m_Q_origin_th[i]->setMaximum(+99.9999);
		m_Q_origin_th[i]->setSingleStep(0.01);
		m_Q_origin_th[i]->setValue(0.);
		m_Q_origin_th[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_origin_th[i]->setPrefix(hklPrefix[i]);
		m_Q_origin_th[i]->setToolTip("Starting momentum transfer.");

		m_Q_dir1_th[i]->setDecimals(4);
		m_Q_dir1_th[i]->setMinimum(-99.9999);
		m_Q_dir1_th[i]->setMaximum(+99.9999);
		m_Q_dir1_th[i]->setSingleStep(0.01);
		m_Q_dir1_th[i]->setValue(i == 0 ? 1. : 0.);
		m_Q_dir1_th[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_dir1_th[i]->setPrefix(hklPrefix[i]);
		m_Q_dir1_th[i]->setToolTip("Direction of momentum transfer along the first axis.");

		m_Q_dir2_th[i]->setDecimals(4);
		m_Q_dir2_th[i]->setMinimum(-99.9999);
		m_Q_dir2_th[i]->setMaximum(+99.9999);
		m_Q_dir2_th[i]->setSingleStep(0.01);
		m_Q_dir2_th[i]->setValue(i == 1 ? 1. : 0.);
		m_Q_dir2_th[i]->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
		m_Q_dir2_th[i]->setPrefix(hklPrefix[i]);
		m_Q_dir2_th[i]->setToolTip("Direction of momentum transfer along the second axis.");
	}

	for(int i = 0; i < 2; ++i)
	{
		m_num_Q_th[i]->setMinimum(2);
		m_num_Q_th[i]->setMaximum(9999);
		m_num_Q_th[i]->setSingleStep(1);
		m_num_Q_th[i]->setValue(64);
	}

	m_T_start_th = new QDoubleSpinBox(panel);
	m_T_start_th->setValue(0.1);
	m_T_start_th->setToolTip("Start temperature.");

	m_T_end_th = new QDoubleSpinBox(panel);
	m_T_end_th->setValue(50.);
	m_T_end_th->setToolTip("End temperature.");

	for(QDoubleSpinBox *spin : { m_T_start_th, m_T_end_th })
	{
		spin->setDecimals(4);
		spin->setMinimum(0.0001);
		spin->setMaximum(999.9999);
		spin->setSingleStep(0.1);
		spin->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	}

	// number of Q points in the plot
	m_num_T_th = new QSpinBox(panel);
	m_num_T_th->setMinimum(1);
	m_num_T_th->setMaximum(99999);
	m_num_T_th->setValue(128);
	m_num_T_th->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_num_T_th->setToolTip("Number of temperatures to calculate.");

	// main dispersion button
	QPushButton *btnMainQ = new QPushButton("From Main Q", panel);
	btnMainQ->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Preferred);
	btnMainQ->setToolTip("Set the Q origin and directions from the dispersion in the main window.");

	// minimum cutoff for filtering numerical artefacts in kappa calculation
	m_k_filter_min_enable_th = new QCheckBox("Minimum κ:", panel);
	m_k_filter_min_enable_th->setChecked(false);
	m_k_filter_min_enable_th->setToolTip("Enable minimum cutoff thermal Hall conductivity for filtering numerical artefacts.");

	m_k_filter_min_th = new QDoubleSpinBox(panel);
	m_k_filter_min_th->setDecimals(4);
	m_k_filter_min_th->setMinimum(-999999.9999);
	m_k_filter_min_th->setMaximum(999999.9999);
	m_k_filter_min_th->setSingleStep(1.);
	m_k_filter_min_th->setValue(-100.);
	m_k_filter_min_th->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_k_filter_min_th->setToolTip("Minimum cutoff thermal Hall conductivity for filtering numerical artefacts.");

	// maximum cutoff for filtering numerical artefacts in thermal hall conductivity
	m_k_filter_max_enable_th = new QCheckBox("Maximum κ:", panel);
	m_k_filter_max_enable_th->setChecked(false);
	m_k_filter_max_enable_th->setToolTip("Enable maximum cutoff thermal Hall conductivity for filtering numerical artefacts.");

	m_k_filter_max_th = new QDoubleSpinBox(panel);
	m_k_filter_max_th->setDecimals(4);
	m_k_filter_max_th->setMinimum(-999999.9999);
	m_k_filter_max_th->setMaximum(999999.9999);
	m_k_filter_max_th->setSingleStep(1.);
	m_k_filter_max_th->setValue(100.);
	m_k_filter_max_th->setSizePolicy(QSizePolicy{QSizePolicy::Expanding, QSizePolicy::Preferred});
	m_k_filter_max_th->setToolTip("Maximum cutoff thermal Hall conductivity for filtering numerical artefacts.");

	// progress bar
	m_progress_th = new QProgressBar(panel);
	m_progress_th->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);

	// start/stop button
	m_btnStartStop_th = new QPushButton("Calculate", panel);
	m_btnStartStop_th->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Preferred);

	int y = 0;
	QGridLayout *grid = new QGridLayout(panel);
	grid->setSpacing(4);
	grid->setContentsMargins(6, 6, 6, 6);
	grid->addWidget(m_plot_th, y++, 0, 1, 4);
	grid->addWidget(new QLabel("Q Origin (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_origin_th[0], y, 1, 1, 1);
	grid->addWidget(m_Q_origin_th[1], y, 2, 1, 1);
	grid->addWidget(m_Q_origin_th[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Direction 1 (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_dir1_th[0], y, 1, 1, 1);
	grid->addWidget(m_Q_dir1_th[1], y, 2, 1, 1);
	grid->addWidget(m_Q_dir1_th[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Direction 2 (rlu):", this), y, 0, 1, 1);
	grid->addWidget(m_Q_dir2_th[0], y, 1, 1, 1);
	grid->addWidget(m_Q_dir2_th[1], y, 2, 1, 1);
	grid->addWidget(m_Q_dir2_th[2], y++, 3, 1, 1);
	grid->addWidget(new QLabel("Q Grid Points:", this), y, 0, 1, 1);
	grid->addWidget(m_num_Q_th[0], y, 1, 1, 1);
	grid->addWidget(m_num_Q_th[1], y, 2, 1, 1);
	grid->addWidget(btnMainQ, y++, 3, 1, 1);
	grid->addWidget(new QLabel("T Start (K):", this), y, 0, 1, 1);
	grid->addWidget(m_T_start_th, y, 1, 1, 1);
	grid->addWidget(new QLabel("T End (K):", this), y, 2, 1, 1);
	grid->addWidget(m_T_end_th, y++, 3, 1, 1);
	grid->addWidget(new QLabel("T Count:", this), y, 0, 1, 1);
	grid->addWidget(m_num_T_th, y++, 1, 1, 1);
	grid->addWidget(m_k_filter_min_enable_th, y, 0, 1, 1);
	grid->addWidget(m_k_filter_min_th, y, 1, 1, 1);
	grid->addWidget(m_k_filter_max_enable_th, y, 2, 1, 1);
	grid->addWidget(m_k_filter_max_th, y++, 3, 1, 1);
	grid->addWidget(m_progress_th, y, 0, 1, 3);
	grid->addWidget(m_btnStartStop_th, y++, 3, 1, 1);

	// calculation
	connect(m_btnStartStop_th, &QAbstractButton::clicked, [this]()
	{
		// behaves as start or stop button?
		if(m_calcEnabled_th)
			CalculateThermalHallConductivity();
		else
			m_stopRequested_th = true;
	});
	
	connect(btnMainQ, &QAbstractButton::clicked, this, &TopologyDlg::MapQFromMainQTh);
	connect(m_k_filter_min_enable_th, &QCheckBox::toggled, m_k_filter_min_th, &QDoubleSpinBox::setEnabled);
	connect(m_k_filter_min_enable_th, &QCheckBox::toggled, [this]() { PlotThermalHallConductivity(); });
	connect(m_k_filter_min_th, static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
		[this]() { PlotThermalHallConductivity(); });
	connect(m_k_filter_max_enable_th, &QCheckBox::toggled, m_k_filter_max_th, &QDoubleSpinBox::setEnabled);
	connect(m_k_filter_max_enable_th, &QCheckBox::toggled, [this]() { PlotThermalHallConductivity(); });
	connect(m_k_filter_max_th, static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
		[this]() { PlotThermalHallConductivity(); });
	connect(m_plot_th, &QCustomPlot::mouseMove, this, &TopologyDlg::ThermalHallConductivityPlotMouseMove);
	connect(m_plot_th, &QCustomPlot::mousePress, this, &TopologyDlg::ThermalHallConductivityPlotMousePress);
	connect(acRescalePlot, &QAction::triggered, [this]() { RescaleThermalHallConductivityPlot(); } );
	connect(acSaveFigure, &QAction::triggered, this, &TopologyDlg::SaveThermalHallConductivityPlotFigure);
	connect(acSaveData, &QAction::triggered, this, &TopologyDlg::SaveThermalHallConductivityData);
	connect(acUseLog, &QAction::toggled, [this](bool checked)
	{
		if(!m_plot_th)
			return;

		m_plot_th->yAxis->setScaleType(
			checked ? QCPAxis::stLogarithmic : QCPAxis::stLinear);
		m_plot_th->replot();
	});

	m_k_filter_min_th->setEnabled(m_k_filter_min_enable_th->isChecked());
	m_k_filter_max_th->setEnabled(m_k_filter_max_enable_th->isChecked());
	EnableThermalHallConductivityCalculation();

	return panel;
}



/**
 * set the Q position and directions from the main window's Q start and end points
 */
void TopologyDlg::MapQFromMainQTh()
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
		m_Q_origin_th[i]->setValue(m_Qstart[i]);
		m_Q_dir1_th[i]->setValue(Qdir1[i]);
		m_Q_dir2_th[i]->setValue(Qdir2[i]);
	}
}



/**
 * get the Q origin and direction vectors
 */
std::tuple<t_vec3_real, t_vec3_real, t_vec3_real> TopologyDlg::GetMapQVectorsTh() const
{
	t_vec3_real Q_origin = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_origin_th[0]->value(),
		(t_real)m_Q_origin_th[1]->value(),
		(t_real)m_Q_origin_th[2]->value(),
	});

	t_vec3_real Q_dir_1 = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_dir1_th[0]->value(),
		(t_real)m_Q_dir1_th[1]->value(),
		(t_real)m_Q_dir1_th[2]->value(),
	});

	t_vec3_real Q_dir_2 = tl2::create<t_vec3_real>(
	{
		(t_real)m_Q_dir2_th[0]->value(),
		(t_real)m_Q_dir2_th[1]->value(),
		(t_real)m_Q_dir2_th[2]->value(),
	});

	return std::make_tuple(std::move(Q_origin), std::move(Q_dir_1), std::move(Q_dir_2));
}



/**
 * toggle between "calculate" and "stop" button
 */
void TopologyDlg::EnableThermalHallConductivityCalculation(bool enable)
{
	m_calcEnabled_th = enable;

	if(enable)
	{
		m_btnStartStop_th->setText("Calculate");
		m_btnStartStop_th->setToolTip("Start calculation.");
		if(g_use_icons)
			m_btnStartStop_th->setIcon(QIcon::fromTheme("media-playback-start"));
	}
	else
	{
		m_btnStartStop_th->setText("Stop");
		m_btnStartStop_th->setToolTip("Stop running calculation.");
		if(g_use_icons)
			m_btnStartStop_th->setIcon(QIcon::fromTheme("media-playback-stop"));
	}
}



/**
 * calculate the thermal hall conductivity
 */
void TopologyDlg::CalculateThermalHallConductivity()
{
	if(!m_dyn)
		return;

	BOOST_SCOPE_EXIT(this_)
	{
		this_->EnableThermalHallConductivityCalculation(true);
	} BOOST_SCOPE_EXIT_END
	EnableThermalHallConductivityCalculation(false);

	ClearThermalHallConductivityPlot(false);

	// get settings
	t_size Q_count_1 = m_num_Q_th[0]->value();
	t_size Q_count_2 = m_num_Q_th[1]->value();
	t_size T_count = m_num_T_th->value();

	// calculate thermal hall conductivity
	t_magdyn dyn = *m_dyn;
	dyn.SetUniteDegenerateEnergies(false);

	m_stopRequested_th = false;
	m_progress_th->setMinimum(0);
	m_progress_th->setMaximum(T_count);
	m_progress_th->setValue(0);

	m_data_T_th.clear();
	m_data_kappa_th.clear();
	m_data_T_th.resize(T_count);
	m_data_kappa_th.resize(T_count);

	auto [Q_origin, Q_dir_1, Q_dir_2] = GetMapQVectorsTh();
	t_real T_start = m_T_start_th->value();
	t_real T_end = m_T_end_th->value();

	if(tl2::count_bz<t_vec3_real>(Q_dir_1, Q_dir_2, g_eps) == 0)
	{
		ShowError("Thermal Hall conductivity calculation needs a full Brillouin zone.");
		return;
	}

	m_status->setText(QString("Calculating in %1 threads...").arg(g_num_threads));

	tl2::Stopwatch<t_real> stopwatch;
	stopwatch.start();

	// TODO: allow stopping of threads and show actual progress
	m_data_T_th = tl2::linspace<t_real>(T_start, T_end, T_count);
	m_data_kappa_th = dyn.CalcThermalHallConductivity(
		Q_origin, Q_dir_1, Q_dir_2, Q_count_1, Q_count_2, m_data_T_th, g_num_threads);

	stopwatch.stop();
	m_progress_th->setValue(T_count);

	// show elapsed time
	std::ostringstream ostrMsg;
	ostrMsg.precision(g_prec_gui);
	ostrMsg << "Calculation";
	if(m_stopRequested_th)
		ostrMsg << " stopped ";
	else
		ostrMsg << " finished ";
	ostrMsg << "after " << stopwatch.GetDur() << " s.";
	m_status->setText(ostrMsg.str().c_str());

	PlotThermalHallConductivity();
}



/**
 * calculate the filtered data sets and plot the thermal hall conductivity
 */
void TopologyDlg::PlotThermalHallConductivity()
{
	if(!m_plot_th)
		return;

	ClearThermalHallConductivityPlot(false);

	if(m_data_T_th.size() == 0 || m_data_kappa_th.size() == 0)
	{
		m_plot_th->replot();
		return;
	}

	// get settings
	t_real min_k = m_k_filter_min_th->value();
	t_real max_k = m_k_filter_max_th->value();
	bool min_k_enabled = m_k_filter_min_enable_th->isChecked();
	bool max_k_enabled = m_k_filter_max_enable_th->isChecked();

	if(min_k > max_k)
	{
		std::swap(min_k, max_k);
		std::swap(min_k_enabled, max_k_enabled);
	}

	t_size num_pts = std::min(m_data_T_th.size(), m_data_kappa_th.size());

	// filtered data
	QVector<qreal> Ts_data, ks_data;

	for(t_size idx = 0; idx < num_pts; ++idx)
	{
		t_real T = m_data_T_th[idx];
		t_real k = m_data_kappa_th[idx];

		if(min_k_enabled && k < min_k)
			continue;
		if(max_k_enabled && k > max_k)
			continue;

		Ts_data.push_back(T);
		ks_data.push_back(k);
	}

	if(Ts_data.size() == 0 || ks_data.size() == 0)
	{
		m_plot_th->replot();
		return;
	}

	// sort filtered data by Q
	auto sort_data = [](QVector<qreal>& Tvec, QVector<qreal>& Kvec)
	{
		std::vector<std::size_t> perm = tl2::get_perm(Tvec.size(),
			[&Tvec](std::size_t idx1, std::size_t idx2) -> bool
		{
			return Tvec[idx1] < Tvec[idx2];
		});

		Tvec = tl2::reorder(Tvec, perm);
		Kvec = tl2::reorder(Kvec, perm);
	};

	sort_data(Ts_data, ks_data);

	// plot
	QCPCurve *curve = new QCPCurve(m_plot_th->xAxis, m_plot_th->yAxis);

	QPen pen = curve->pen();
	const QColor colFull = get_linear_colour<QColor, t_real>(0, 1);
	pen.setColor(colFull);
	pen.setWidthF(2.);

	curve->setPen(pen);
	curve->setLineStyle(QCPCurve::lsLine);
	curve->setScatterStyle(QCPScatterStyle(QCPScatterStyle::ssNone, 1));
	curve->setAntialiased(true);
	curve->setData(Ts_data, ks_data);
	curve->setVisible(true);

	// T range
	t_real T_min = *Ts_data.begin();
	t_real T_max = *Ts_data.rbegin();

	// kappa range
	t_real k_min = std::numeric_limits<t_real>::max();
	t_real k_max = -k_min;
	auto [min_k_iter, max_k_iter] = std::minmax_element(ks_data.begin(), ks_data.end());
	if(min_k_iter != ks_data.end() && max_k_iter != ks_data.end())
	{
		t_real k_range = *max_k_iter - *min_k_iter;

		k_max = std::max<t_real>(k_max, *max_k_iter + k_range*0.05);
		k_min = std::min<t_real>(k_min, *min_k_iter - k_range*0.05);
	}

	//m_curves_th.push_back(curve);

	// set ranges
	m_plot_th->xAxis->setRange(T_min, T_max);
	m_plot_th->yAxis->setRange(k_min, k_max);

	// set font
	m_plot_th->setFont(font());
	m_plot_th->xAxis->setLabelFont(font());
	m_plot_th->yAxis->setLabelFont(font());
	m_plot_th->xAxis->setTickLabelFont(font());
	m_plot_th->yAxis->setTickLabelFont(font());

	m_plot_th->replot();
}



/**
 * show current cursor coordinates
 */
void TopologyDlg::ThermalHallConductivityPlotMouseMove(QMouseEvent* evt)
{
	if(!m_status)
		return;

	t_real temp = m_plot_th->xAxis->pixelToCoord(evt->pos().x());
	t_real kappa = m_plot_th->yAxis->pixelToCoord(evt->pos().y());

	// write status
	QString status("T = %1 K, κ = %2 W/K.");
	status = status
		.arg(temp, 0, 'g', g_prec_gui)
		.arg(kappa, 0, 'g', g_prec_gui);

	m_status->setText(status);
}



/**
 * show plot context menu
 */
void TopologyDlg::ThermalHallConductivityPlotMousePress(QMouseEvent* evt)
{
	// show context menu
	if(evt->buttons() & Qt::RightButton)
	{
		if(!m_menuPlot_th)
			return;
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
		QPoint pos = evt->globalPos();
#else
		QPoint pos = evt->globalPosition().toPoint();
#endif
		m_menuPlot_th->popup(pos);
		evt->accept();
	}
}



/**
 * rescale plot axes to fit the content
 */
void TopologyDlg::RescaleThermalHallConductivityPlot()
{
	if(!m_plot_th)
		return;

	m_plot_th->rescaleAxes();
	m_plot_th->replot();
}



/**
 * clears the berry curature graph
 */
void TopologyDlg::ClearThermalHallConductivityPlot(bool replot)
{
	//m_data_T_th.clear();
	//m_data_kappa_th.clear();

	if(m_plot_th)
	{
		m_plot_th->clearPlottables();
		if(replot)
			m_plot_th->replot();
	}
}



/**
 * save plot as image file
 */
void TopologyDlg::SaveThermalHallConductivityPlotFigure()
{
	if(!m_plot_th)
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

	if(!m_plot_th->savePdf(filename))
		ShowError(QString("Could not save figure to file \"%1\".").arg(filename).toStdString().c_str());
}



/**
 * save plot as data file
 */
void TopologyDlg::SaveThermalHallConductivityData()
{
	if(m_data_T_th.size() == 0 || m_data_kappa_th.size() == 0)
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

	ofstr << "#\n"
		<< "# Created by Magpie " << MAGPIE_VER << "\n"
		<< "# Author: Tobias Weber\n"
		<< "# URL: https://github.com/ILLGrenoble/magpie\n"
		<< "# DOI: https://doi.org/10.5281/zenodo.16180814\n"
		<< "# User: " << user << "\n"
		<< "# Date: " << tl2::epoch_to_str<t_real>(tl2::epoch<t_real>()) << "\n"
		<< "#\n\n";

	// write column header
	ofstr << std::setw(field_len) << std::left << "# T" << " ";
	ofstr << std::setw(field_len) << std::left << "k" << " ";
	ofstr << "\n";

	// write data
	for(t_size idx = 0; idx < std::min(m_data_T_th.size(), m_data_kappa_th.size()); ++idx)
	{
		ofstr << std::setw(field_len) << std::left << m_data_T_th[idx] << " ";
		ofstr << std::setw(field_len) << std::left << m_data_kappa_th[idx] << " ";

		ofstr << "\n";
	}

	ofstr.flush();
}
// ============================================================================
