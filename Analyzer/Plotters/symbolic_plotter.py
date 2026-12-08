#
# Copyright (C) 2025 Julian Czarnecki
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# If you use this code for scientific research, please cite:
# J. Czarnecki et. al.,
# "Superconducting gap symmetry of 2DEG at (111)-oriented LaAlO3/SrTiO3 interface",
# arXiv:2508.05075 (2025).
# https://arxiv.org/abs/2508.05075


import colorcet as cc
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

from Analyzer.Plotters.dispersion_plotter import DispersionPlotter

plt.set_loglevel(level="critical")


def plot_matrix_mozaique_k_space(matrix_func, dim: int, N: int = 100):
  dispersionPlotter = DispersionPlotter("./")
  kx_tab = np.linspace(-5, 5, N)
  ky_tab = np.linspace(-5, 5, N)

  figAbs, axesAbs = plt.subplots(dim, dim, figsize=(12, 12), dpi=400)
  figPhase, axesPhase = plt.subplots(dim, dim, figsize=(12, 12), dpi=400)

  for iMatrix in range(dim):
    for jMatrix in range(dim):
      heatmap = np.zeros((N, N), dtype=np.complex128)
      for i, kx in enumerate(kx_tab):
        for j, ky in enumerate(ky_tab):
          matrix_numpy = matrix_func(kx, ky)
          matrix_elem = matrix_numpy[iMatrix, jMatrix]
          heatmap[i, j] = matrix_elem
      c = axesAbs[iMatrix][jMatrix].pcolormesh(kx_tab, ky_tab, np.abs(heatmap), cmap="cool")
      # cbar = figAbs.colorbar(c, ax=axesAbs[iMatrix][jMatrix], location="right", shrink=0.9)
      dispersionPlotter.plotFirstBrillouinZoneBoundary(ax=axesAbs[iMatrix][jMatrix])
      axesAbs[iMatrix][jMatrix].set_xticklabels([])
      axesAbs[iMatrix][jMatrix].set_yticklabels([])

      c = axesPhase[iMatrix][jMatrix].pcolormesh(
        kx_tab, ky_tab, np.arctan2(heatmap.imag, heatmap.real) / np.pi, cmap="hsv"
      )
      # cbar = figPhase.colorbar(c, ax=plt.gca(), location="right", shrink=0.9)
      dispersionPlotter.plotFirstBrillouinZoneBoundary(ax=axesPhase[iMatrix][jMatrix])
      axesPhase[iMatrix][jMatrix].set_xticklabels([])
      axesPhase[iMatrix][jMatrix].set_yticklabels([])

  figAbs.subplots_adjust(wspace=0.0, hspace=0.0)
  figPhase.subplots_adjust(wspace=0.0, hspace=0.0)
  plt.show()


def plot_matrix_elem_map_k_space(matrix_func, i_band: int, j_band: int, N: int = 100):
  heatmap = np.zeros((N, N), dtype=np.complex128)

  kx_tab = np.linspace(-2.5, 2.5, N)
  ky_tab = np.linspace(-2.5, 2.5, N)

  for i, kx in enumerate(kx_tab):
    for j, ky in enumerate(ky_tab):
      matrix_numpy = matrix_func(kx, ky)
      matrix_elem = matrix_numpy[i_band, j_band]
      heatmap[i, j] = matrix_elem

  dispersionPlotter = DispersionPlotter("./")
  cmapPhase = dispersionPlotter.shiftCmap(cc.cm.cyclic_tritanopic_cwrk_40_100_c20, -0.75)
  cmapAbs = "Greys"

  fig, (axAbs, axIm) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
  axAbs.set_xlabel(r"$k_x~(\tilde{a}^{-1})$")
  axIm.set_xlabel(r"$k_x~(\tilde{a}^{-1})$")
  axAbs.set_ylabel(r"$k_y~(\tilde{a}^{-1})$")

  c = axAbs.pcolormesh(kx_tab, ky_tab, np.abs(heatmap), cmap=cmapAbs)
  dispersionPlotter.plotFirstBrillouinZoneBoundary(ax=axAbs)
  axAbs.set_aspect("equal")
  cbar = fig.colorbar(c, ax=axAbs, location="right", shrink=0.9)

  c = axIm.pcolormesh(kx_tab, ky_tab, np.arctan2(heatmap.imag, heatmap.real) / np.pi, cmap=cmapPhase)
  dispersionPlotter.plotFirstBrillouinZoneBoundary(ax=axIm)
  axIm.set_aspect("equal")
  cbar = fig.colorbar(c, ax=axIm, location="right", shrink=0.9)
  cbar.set_ticks([-1.0, -0.5, 0, 0.5, 1.0])

  plt.show()


def plot_matrix(matrix_numpy, nOrbitals: int):
  import matplotlib.colors as mcolors

  dim = matrix_numpy.shape[0]

  plt.pcolormesh(
    np.abs(matrix_numpy),
    cmap="magma",
    edgecolors="black",
    linewidth=0.5,
    norm=mcolors.LogNorm(),
  )
  plt.gca().invert_yaxis()
  plt.colorbar(label="Value")
  for i in range(nOrbitals, dim, nOrbitals):
    plt.axhline(i, color="#09E3EB", linewidth=1)
    plt.axvline(i, color="#09E3EB", linewidth=1)
  plt.axhline(dim // 2, color="#FFB000", linewidth=2)
  plt.axvline(dim // 2, color="#FFB000", linewidth=2)

  plt.show()

  plt.pcolormesh(
    np.arctan2(matrix_numpy.imag, matrix_numpy.real) / np.pi, cmap="hsv", edgecolors="black", linewidth=0.5
  )
  plt.gca().invert_yaxis()
  plt.colorbar(label=r"Phase [$\pi$]")
  for i in range(nOrbitals, dim, nOrbitals):
    plt.axhline(i, color="#09E3EB", linewidth=1)
    plt.axvline(i, color="#09E3EB", linewidth=1)
  plt.axhline(dim // 2, color="#FFB000", linewidth=2)
  plt.axvline(dim // 2, color="#FFB000", linewidth=2)
  plt.show()
