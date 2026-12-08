# This file is part of LAO-STO.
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

import os
import pathlib
import sys
from typing import Callable

import fortranformat as ff
import numpy as np


class OutputMocker:
  def __init__(self, outputPath: str, nOrbs: int = 3, nBands: int = 1, nSublats: int = 2):
    """
    Constructor for OutputMocker class.
    Parameters:
    outputPath (str): Path to output directory.
    nOrbs (int): Number of orbitals.
    nBands (int): Number of bands.
    nSublats (int): Number of sublattices.
    """
    self.outputPath: str = outputPath
    self.nOrbs: int = nOrbs
    self.nBands: int = nBands
    self.nSublats: int = nSublats
    self.nNeighbors: int = 6
    self.nNextNeighbors: int = 6
    self.nNeighboursPerUnitCell: int = self.nNeighbors + self.nNextNeighbors
    self.nSpins: int = 2
    self.layerCouplings = 2 * (self.nSublats - 1)
    self.allDegreesOfFreedom = self.nSpins * self.nOrbs * self.nSublats

  def mockChargeOutput(self) -> None:
    """
    Produces an artificial Charge_dens_final.dat file in a directory specified by self.outputPath.
    """
    mockChargeValue = 1.0  # Value is not relevant unless Hubbard interaction is turned on.
    fortFormat = ff.FortranRecordWriter("(4I5, 1E15.5)")
    with open(os.path.join(self.outputPath, "OutputData", "Charge_dens_final.dat"), "w") as f:
      print(" #band spin lattice orbital Charge", file=f)
      for band in range(self.nBands):
        for iBand in range(self.allDegreesOfFreedom):
          line = fortFormat.write([band + 1, iBand + 1, mockChargeValue])
          print(line, file=f)

  def mockGammaOutput(
    self,
    gammaCallback: Callable[[int, int, int, int], complex],
  ) -> None:
    """
    Produces an artificial Gamma_SC_final.dat file in a directory specified by self.outputPath.
    Resultng Gamma is a linear combination of symmetries specified in symmetriesWeightsDict.
    Magnitude of the Gamma is specified by gammaAmplitudeDict.

    Parameters:
    gammaAmplitudeDict (dict[str, np.complex128]): Dictionary specifying amplitudes of symmetries for nearest and next-nearest neighbors.
    symmetriesWeightsDict (dict[str, dict[str, float]]): Dictionary specifying weights of symmetries for nearest and next-nearest neighbors.
    """

    fortFormat = ff.FortranRecordWriter("(4I5, 2E15.5)")

    with open(os.path.join(self.outputPath, "OutputData", "Gamma_SC_final.dat"), "w") as f:
      print(" #band i_band j_band neighbour Re(Gamma) Im(Gamma)", file=f)
      for band in range(self.nBands):
        for iBand in range(self.allDegreesOfFreedom):
          for jBand in range(self.allDegreesOfFreedom):
            # for neigh in range(self.nNeighboursPerUnitCell + 1):
            gamma = gammaCallback(band, iBand, jBand, 0)
            line = fortFormat.write([band + 1, iBand + 1, jBand + 1, 0, gamma.real, gamma.imag])
            print(line, file=f)
          print("", file=f)
          print("", file=f)
