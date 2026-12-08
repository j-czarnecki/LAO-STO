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

import logging

import numpy as np
import pandas as pd
import sympy as sp
from tqdm import tqdm

from GroupTheory.basis_matrices import NeighborMode
from Lattice.neighbours_generator import NeighboursGenerator, Shell

try:
  from IPython.display import display
except ImportError:
  display = print


logger = logging.getLogger(__name__)


class DataTransformer:
  def __init__(self):
    pass

  @staticmethod
  def transformRawGammaDataframeToSymmetryResolved(
    gammasDf: pd.DataFrame,
    xKeywords: tuple[str, ...],
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]],
    shell: NeighborMode | int,
    nSpins: int = 2,
    nOrbitals: int = 3,
    nSublats: int = 3,
  ) -> pd.DataFrame:
    """
    Projects pairing amplitudes of a single coordination shell onto symmetry-resolved pairing matrices.
    The basis-matrix decomposition of the pairing matrices does not depend on the amplitudes, it is computed once by
    SymmetryResolver.getPairingMatricesDecomposition and can be merged on the 'symmetry' column.

    Parameters:
    gammasDf: pd.DataFrame
      Raw gamma data (columns band, i_band, j_band, neighbor, gammaRe, gammaIm and xKeywords).
    xKeywords: tuple[str, ...]
      Parameters, for every combination of which the projection is computed.
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]]
      For every irrep, a list of pairing matrices, each given as a list of matrices per pairing vector of the shell.
      Has to be built for the same single shell, see RealSpaceAssembler.getRealSpaceBasis.
    shell: NeighborMode | int
      Number of the coordination shell (0: onsite, 1: nearest, 2: next-nearest, ...).
    nSpins, nOrbitals, nSublats: int
      Dimensions of the spin, orbital and sublattice degrees of freedom of the gamma matrices.
    """

    shellInfo: Shell = NeighboursGenerator().getShell(DataTransformer.__getShellIndex(shell))

    symmetryGammas: list[dict] = []

    for paramValues, group in tqdm(gammasDf.groupby([*xKeywords])):
      gammaMatrices: list[sp.Matrix] = DataTransformer.__getShellGammaMatrices(
        group,
        shellInfo,
        nSpins=nSpins,
        nOrbitals=nOrbitals,
        nSublats=nSublats,
      )

      for irrep, pairingMatrices in pairingMatricesIrDict.items():
        for i, deltaList in enumerate(pairingMatrices):
          if len(deltaList) != len(gammaMatrices):
            raise ValueError(
              f"Pairing matrices of {irrep} contain {len(deltaList)} pairing vectors, but shell r={shellInfo.index} "
              f"has {len(gammaMatrices)}. pairingMatricesIrDict has to be built for the same single shell."
            )

          # Frobenius inner product summed over pairing vectors of the shell
          projectionAccumulated = sp.S(0)
          for delta, gammaMatrix in zip(deltaList, gammaMatrices):
            projectionAccumulated += (delta.H * gammaMatrix).trace()

          projectionRe, projectionIm = sp.expand(projectionAccumulated).as_real_imag()

          newRowDict = {}
          for nParam, xKeyword in enumerate(xKeywords):
            newRowDict[xKeyword] = paramValues[nParam]
          newRowDict["shell"] = shellInfo.index
          newRowDict["symmetry"] = DataTransformer.getSymmetryName(irrep, i)
          # TODO: normalize the projection value by the number of neighbors.
          newRowDict["gammaRe"] = float(projectionRe)
          newRowDict["gammaIm"] = float(projectionIm)

          symmetryGammas.append(newRowDict)

    symmetryGammasDf = pd.DataFrame(symmetryGammas)
    return symmetryGammasDf

  @staticmethod
  def getSymmetryName(irrep: str, index: int) -> str:
    """Name of the index-th pairing matrix of an irrep, e.g. A_1^{(0)}."""
    return f"{irrep}^{{({index})}}"

  @staticmethod
  def transformGammaDataframeToSympyMatrices(
    gammaDf: pd.DataFrame,
    shell: NeighborMode | int,
    nSpins: int,
    nOrbitals: int,
    nSublats: int,
  ) -> list[sp.Matrix]:
    """
    Builds pairing matrices of a single coordination shell from raw gamma data.

    Parameters:
    gammaDf: pd.DataFrame
      Raw gamma data of a single simulation (columns band, i_band, j_band, neighbor, gammaRe, gammaIm).
    shell: NeighborMode | int
      Number of the coordination shell (0: onsite, 1: nearest, 2: next-nearest, ...).

    Returns:
    gammaMatrices: list[sp.Matrix]
      One matrix per pairing vector of the shell, ordered as the vectors of Lattice.neighbours_generator.Shell,
      i.e. as the neighbour basis of BasisMatricesFactory.getNeighborsBasis.
    """
    shellInfo: Shell = NeighboursGenerator().getShell(DataTransformer.__getShellIndex(shell))
    return DataTransformer.__getShellGammaMatrices(gammaDf, shellInfo, nSpins, nOrbitals, nSublats)

  @staticmethod
  def __getShellGammaMatrices(
    gammaDf: pd.DataFrame,
    shell: Shell,
    nSpins: int,
    nOrbitals: int,
    nSublats: int,
  ) -> list[sp.Matrix]:
    """
    Matrix element (i, j) of the k-th returned matrix is read from the neighbour index
    shell.fortranIndices[c][k], where c = (sublattice_j - sublattice_i) mod 3, consistently with COMPUTE_SC.
    Elements whose sublattice class does not belong to the shell are zero.
    """
    totalDim = nSpins * nSublats * nOrbitals

    maxNeighborRequired = max(max(indices) for indices in shell.fortranIndices.values())
    maxNeighborAvailable = int(gammaDf["neighbor"].max())
    if maxNeighborAvailable < maxNeighborRequired:
      raise ValueError(
        f"Shell r={shell.index} requires neighbour indices up to {maxNeighborRequired}, but the data contains only "
        f"up to {maxNeighborAvailable}. Was the simulation compiled with LONG_RANGE_PAIRING?"
      )

    # TODO: build the gamma matrices per subband. At the moment np.add.at sums the contributions of all subbands
    #  (the "band" column of gammaDf) into one matrix per neighbour, so the symmetry projections are computed
    #  for the subband-summed gap only. A per-subband result requires grouping by "band" (or an extra array axis)
    #  and propagating the subband index to transformRawGammaDataframeToSymmetryResolved.
    gammaArray = np.zeros((maxNeighborAvailable + 1, totalDim, totalDim), dtype=np.complex128)
    np.add.at(
      gammaArray,
      (
        gammaDf["neighbor"].to_numpy(dtype=np.int64),
        gammaDf["i_band"].to_numpy(dtype=np.int64) - 1,
        gammaDf["j_band"].to_numpy(dtype=np.int64) - 1,
      ),
      gammaDf["gammaRe"].to_numpy() + 1j * gammaDf["gammaIm"].to_numpy(),
    )

    gammaMatrices = [sp.zeros(totalDim, totalDim) for _ in range(len(shell.vectors))]
    for i in range(1, totalDim + 1):
      _, iSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(i, nSpins, nOrbitals, nSublats)
      for j in range(1, totalDim + 1):
        _, jSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(j, nSpins, nOrbitals, nSublats)

        neighborIndices = shell.fortranIndices.get((jSublatIndex - iSublatIndex) % 3)
        if neighborIndices is None:
          continue
        for k, neighbor in enumerate(neighborIndices):
          gammaMatrices[k][i - 1, j - 1] = complex(gammaArray[neighbor, i - 1, j - 1])

    return gammaMatrices

  @staticmethod
  def __getShellIndex(shell: NeighborMode | int) -> int:
    return shell.value if isinstance(shell, NeighborMode) else shell

  @staticmethod
  def getDegreesOfFreedomFromIndex(index: int, nSpins: int, nOrbitals: int, nSublats: int) -> tuple[int, int, int]:
    orbIndex = (index - 1) % nOrbitals
    sublatIndex = ((index - 1) // nOrbitals) % nSublats
    spinIndex = ((index - 1) // (nOrbitals * nSublats)) % nSpins

    return orbIndex, sublatIndex, spinIndex
