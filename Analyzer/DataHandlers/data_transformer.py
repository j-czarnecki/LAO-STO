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
from sympy.printing import latex
from tqdm import tqdm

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
    pairingMatricesIrDict: dict[str, list[sp.Matrix]],
    neighborMode: str,
    getBasisMatricesDecomposition: bool = False,
    symResolver=None,  #: SymmetryResolver | None = None, TODO: fix circular dependency here
  ) -> pd.DataFrame:

    if getBasisMatricesDecomposition and symResolver is None:
      raise Exception("SymmetryResolver object has to be provided if basis matrices decomposition is to be performed")

    symmetryGammas: list[dict] = []

    for paramValues, group in tqdm(gammasDf.groupby([*xKeywords])):
      # logger.info(paramValues)
      # logger.info(group)

      # Symmetry resolving section
      # TODO: this function should be split into smaller components
      gammaMatrices: list[sp.Matrix] = DataTransformer.transformGammaDataframeToSympyMatrices(
        group,
        nSpins=2,
        nOrbitals=3,
        nSublats=3,
        nNeighborsPerSite=10,
      )
      onsiteGammaMatrices = [gammaMatrices[0]]
      nearestGammaMatrices = gammaMatrices[1:4]
      nextGammaMatrices = gammaMatrices[4:]

      for nIr, irrep in enumerate(pairingMatricesIrDict):
        pairingMatrices = pairingMatricesIrDict[irrep]
        for i, deltaList in enumerate(pairingMatrices):
          projectionAccumulated = 0.0 + 0.0j

          # Sum over neighbors
          # TODO: rethink this approach
          for j, delta in enumerate(deltaList):
            if neighborMode == "onsite":
              result = (delta.H * onsiteGammaMatrices[j]).trace()  # Frobenius inner product
            elif neighborMode == "nearest":
              result = (delta.H * nearestGammaMatrices[j]).trace()  # Frobenius inner product
            elif neighborMode == "next":
              result = (delta.H * nextGammaMatrices[j]).trace()  # Frobenius inner product

            projectionAccumulated += result

          projectionRe, projectionIm = projectionAccumulated.as_real_imag()

          newRowDict = {}
          for nParam, xKeyword in enumerate(xKeywords):
            newRowDict[xKeyword] = paramValues[nParam]
          symmetryName: str = f"{irrep}^{ ({i}) }"
          newRowDict["symmetry"] = symmetryName
          # TODO: normalize the projection value by the number of neighbors.
          newRowDict["gammaRe"] = float(projectionRe)
          newRowDict["gammaIm"] = float(projectionIm)

          if getBasisMatricesDecomposition:
            # Check decomposition into basis matrices and the coefficients
            componentsLabel: str = ""
            for delta in deltaList:
              nonzeroContributions, nonzeroContributionsValues, nonzeroContributionsLabels = (
                symResolver.getEigenvectorBasisComponents(delta)
              )

              for nLabel, labels in enumerate(nonzeroContributionsLabels):
                if not sp.Eq(nonzeroContributionsValues[nLabel], 1):
                  if nLabel != 0 and nonzeroContributionsValues[nLabel].evalf() > 0:
                    componentsLabel += "+ "
                  componentsLabel += f"{latex(nonzeroContributionsValues[nLabel])}"

                for degreeOfFreedomLabel in labels:
                  componentsLabel += f"{degreeOfFreedomLabel} "
            newRowDict["basisMatricesLabel"] = rf"${componentsLabel}$"

          symmetryGammas.append(newRowDict)

    symmetryGammasDf = pd.DataFrame(symmetryGammas)
    return symmetryGammasDf

  @staticmethod
  def transformGammaDataframeToSympyMatrices(
    gammaDf: pd.DataFrame,
    nSpins: int,
    nOrbitals: int,
    nSublats: int,
    nNeighborsPerSite: int,
  ) -> list[sp.Matrix]:
    totalDim = nSpins * nSublats * nOrbitals

    pairingMatrixList = [sp.zeros(totalDim, totalDim) for _ in range(nNeighborsPerSite)]

    for nSubband in gammaDf["band"].unique():
      for i in gammaDf["i_band"].unique():
        for j in gammaDf["j_band"].unique():
          _, iSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(i, nSpins, nOrbitals, nSublats)
          _, jSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(j, nSpins, nOrbitals, nSublats)

          currentMatrixElementDataframe = gammaDf.loc[
            (gammaDf["band"] == nSubband) & (gammaDf["i_band"] == i) & (gammaDf["j_band"] == j)
          ]
          neighborsRe = np.asarray(currentMatrixElementDataframe["gammaRe"])
          neighborsIm = np.asarray(currentMatrixElementDataframe["gammaIm"])
          neighborsCmplx = neighborsRe + 1j * neighborsIm

          isIntralat = iSublatIndex == jSublatIndex
          isForwardInterlat = iSublatIndex < jSublatIndex
          isBackwardInterlat = iSublatIndex > jSublatIndex

          if isIntralat:
            neighborsToIterate = (0, 7, 8, 9, 10, 11, 12)
            neighborsIndexMapping = (0, 4, 5, 6, 7, 8, 9)
          elif isForwardInterlat:
            neighborsToIterate = (1, 2, 3)
            neighborsIndexMapping = neighborsToIterate
          elif isBackwardInterlat:
            neighborsToIterate = (4, 5, 6)
            neighborsIndexMapping = (1, 2, 3)
          else:
            raise Exception("Sublattice index error")

          for n, neighRead in enumerate(neighborsToIterate):
            hopping = neighborsCmplx[neighRead]
            pairingMatrixList[neighborsIndexMapping[n]][i - 1, j - 1] += hopping

    return pairingMatrixList

  @staticmethod
  def getDegreesOfFreedomFromIndex(index: int, nSpins: int, nOrbitals: int, nSublats: int) -> tuple[int, int, int]:
    orbIndex = (index - 1) % nOrbitals
    sublatIndex = ((index - 1) // nOrbitals) % nSublats
    spinIndex = ((index - 1) // (nOrbitals * nSublats)) % nSpins

    return orbIndex, sublatIndex, spinIndex
