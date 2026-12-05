#
# magpy interface test
# @author Tobias Weber <tweber@ill.fr>
# @date 5-december-2026
# @license see 'LICENSE' file
#
# ----------------------------------------------------------------------------
# magpie
# Copyright (C) 2022-2026  Tobias WEBER (Institut Laue-Langevin (ILL),
#                          Grenoble, France).
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 3 of the License.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
# ----------------------------------------------------------------------------
#
# Model based on: https://doi.org/10.1103/PhysRevB.89.134409 .
# 

import numpy
import magpy


# options
save_dispersion        = False  # write dispersion to file
print_dispersion       = False  # write dispersion to console
plot_dispersion        = True   # show dispersion plot
only_positive_energies = False  # ignore magnon annihilation?
save_config_file       = False  # save magdyn file
modelfile              = "topological_kagome.magpie"

# weight scaling and clamp factors
S_scale = 64.
S_min   = 1.
S_max   = 500.

# dispersion plotting range
hkl_start = numpy.array([ -1., -1., -1. ])
hkl_end   = numpy.array([ +1., +1., +1. ])

# number of Qs to calculate on a dispersion direction
num_Q_points = 512


# create the magdyn object
mag = magpy.MagDyn()


# crystal
spacegroup = "P 6/m m m"
mag.SetCrystalLattice(5., 5., 5.,
	90./180.*numpy.pi, 90./180.*numpy.pi, 120./180.*numpy.pi)


# add variables (either register them with magdyn or use them directly)
magpy.add_variable(mag, "J", -1.)
magpy.add_variable(mag, "Dx", 0.)
magpy.add_variable(mag, "Dy", 0.)
magpy.add_variable(mag, "Dz", 0.2)


# add magnetic sites
magpy.add_site(mag, "site",  "0.5", "0.5", "0",  "0", "0", "1",  "1")
magpy.symmetrise_sites(mag, spacegroup)
magpy.print_sites(mag)
print()
#exit()


# add couplings between the sites
magpy.add_coupling(mag, "term",  "site_sym1", "site_sym2",  "0", "0", "0",  "J",  "Dx", "Dy", "Dz")
magpy.symmetrise_couplings(mag, spacegroup)
magpy.print_couplings(mag)
print()
#exit()


# explicitly re-calculate all sites and couplings if needed
# (e.g., when changing the external field after adding the sites)
magpy.calc(mag)


# minimum energy
print("Energy minimum at Q=(000): {:.4f} meV".format(mag.CalcMinimumEnergyQ0()))
print("Ground state energy: {:.4f} meV".format(mag.CalcGroundStateEnergy()))


if save_config_file:
	# save the magpy configuration file for use in the gui program or the convolution fitter
	print("\nSaving configuration to {}...".format(modelfile))
	if not mag.Save(modelfile):
		print("Error saving configuration to {}".format(modelfile))


if save_dispersion:
	# directly calculate a dispersion and write it to a file
	print("\nSaving dispersion to {}...".format("disp.dat"))
	mag.SaveDispersion("disp.dat",
		hkl_start[0], hkl_start[1], hkl_start[2],
		hkl_end[0], hkl_end[1], hkl_end[2],
		num_Q_points)


# manually calculate the same dispersion
print("\nManually calculating dispersion...")
if print_dispersion:
	print("{:>15} {:>15} {:>15} {:>15} {:>15}".format("h", "k", "l", "E", "S(Q,E)"))

data_h, data_k, data_l = [], [], []
data_E, data_S = [], []

for hkl in numpy.linspace(hkl_start, hkl_end, num_Q_points):
	for S in mag.CalcEnergies(hkl[0], hkl[1], hkl[2], False):
		if only_positive_energies and S.E < 0.:
			continue

		weight = S.weight_perp * S_scale
		if weight < S_min:
			weight = S_min
		elif weight > S_max:
			weight = S_max

		data_h.append(hkl[0])
		data_k.append(hkl[1])
		data_l.append(hkl[2])
		data_E.append(S.E)
		data_S.append(weight)

		if print_dispersion:
			print("{:15.4f} {:15.4f} {:15.4f} {:15.4f} {:15.4g}".format(
				hkl[0], hkl[1], hkl[2], S.E, S.weight_perp))


# plot the results
if plot_dispersion:
	print("Plotting dispersion...")

	import matplotlib.pyplot as plot

	fig = plot.figure()

	plt = fig.add_subplot(1, 1, 1)
	plt.set_xlabel("h (rlu)")
	plt.set_ylabel("E (meV)")
	plt.scatter(data_h, data_E, marker = '.', s = data_S)

	plot.tight_layout()
	plot.show()
