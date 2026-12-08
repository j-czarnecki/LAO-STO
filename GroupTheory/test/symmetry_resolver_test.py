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


import math
import os

import pytest
import sympy as sp

from GroupTheory.basis_matrices import (
  BasisMatricesFactory,
  OrbitalMode,
  RealSpaceAssembler,
  SpinMode,
  SublatticeMode,
)
from GroupTheory.symmetry_resolver import SymmetryResolver


class TestSymmetryResolver:
  @pytest.mark.parametrize(
    "realSpaceIndex, nNeighbors, nSublatBasisMatrices, expectedNeighborIndex",
    [
      # All neighbors, two sublattices, canonical basis.
      (0, (1, 3, 6), (2, 2, 2), 0),  # Onsite pairing, 1-st sublattice
      (1, (1, 3, 6), (2, 2, 2), 0),  # Onsite pairing, 2-nd sublattice
      (2, (1, 3, 6), (2, 2, 2), 1),  # Nearest neighbor pairing, A -> B, 1-st nearest neighbor
      (3, (1, 3, 6), (2, 2, 2), 2),  # Nearest neighbor pairing, A -> B, 2-nd nearest neighbor
      (4, (1, 3, 6), (2, 2, 2), 3),  # Nearest neighbor pairing, A -> B, 3-rd nearest neighbor
      (5, (1, 3, 6), (2, 2, 2), 1),  # Nearest neighbor pairing, B -> A, 1-st nearest neighbor
      (6, (1, 3, 6), (2, 2, 2), 2),  # Nearest neighbor pairing, B -> A, 2-nd nearest neighbor
      (7, (1, 3, 6), (2, 2, 2), 3),  # Nearest neighbor pairing, B -> A, 3-rd nearest neighbor
      (8, (1, 3, 6), (2, 2, 2), 4),  # Next neighbor pairing, A -> A, 1-st next neighbor
      (9, (1, 3, 6), (2, 2, 2), 5),  # Next neighbor pairing, A -> A, 2-nd next neighbor
      (10, (1, 3, 6), (2, 2, 2), 6),  # Next neighbor pairing, A -> A, 3-rd next neighbor
      (11, (1, 3, 6), (2, 2, 2), 7),  # Next neighbor pairing, A -> A, 4-th next neighbor
      (12, (1, 3, 6), (2, 2, 2), 8),  # Next neighbor pairing, A -> A, 5-th next neighbor
      (13, (1, 3, 6), (2, 2, 2), 9),  # Next neighbor pairing, A -> A, 6-th next neighbor
      (14, (1, 3, 6), (2, 2, 2), 4),  # Next neighbor pairing, B -> B, 1-st next neighbor
      (15, (1, 3, 6), (2, 2, 2), 5),  # Next neighbor pairing, B -> B, 2-nd next neighbor
      (16, (1, 3, 6), (2, 2, 2), 6),  # Next neighbor pairing, B -> B, 3-rd next neighbor
      (17, (1, 3, 6), (2, 2, 2), 7),  # Next neighbor pairing, B -> B, 4-th next neighbor
      (18, (1, 3, 6), (2, 2, 2), 8),  # Next neighbor pairing, B -> B, 5-th next neighbor
      (19, (1, 3, 6), (2, 2, 2), 9),  # Next neighbor pairing, B -> B, 6-th next neighbor
      # All neighbors, three sublattices,
      # one intra-sublattice basis matrix,
      # two (even and odd) inter-sublattice.
      (0, (1, 3, 6), (1, 2, 1), 0),  # Onsite pairing, intra-sublattice
      (1, (1, 3, 6), (1, 2, 1), 1),  # Nearest neighbor pairing, even, 1-st nearest neighbor
      (2, (1, 3, 6), (1, 2, 1), 2),  # Nearest neighbor pairing, even, 2-nd nearest neighbor
      (3, (1, 3, 6), (1, 2, 1), 3),  # Nearest neighbor pairing, even, 3-rd nearest neighbor
      (4, (1, 3, 6), (1, 2, 1), 1),  # Nearest neighbor pairing, odd, 1-st nearest neighbor
      (5, (1, 3, 6), (1, 2, 1), 2),  # Nearest neighbor pairing, odd, 2-nd nearest neighbor
      (6, (1, 3, 6), (1, 2, 1), 3),  # Nearest neighbor pairing, odd, 3-rd nearest neighbor
      (7, (1, 3, 6), (1, 2, 1), 4),  # Next neighbor pairing, intra-sublattice, 1-st next neighbor
      (8, (1, 3, 6), (1, 2, 1), 5),  # Next neighbor pairing, intra-sublattice, 2-nd next neighbor
      (9, (1, 3, 6), (1, 2, 1), 6),  # Next neighbor pairing, intra-sublattice, 3-rd next neighbor
      (10, (1, 3, 6), (1, 2, 1), 7),  # Next neighbor pairing, intra-sublattice, 4-th next neighbor
      (11, (1, 3, 6), (1, 2, 1), 8),  # Next neighbor pairing, intra-sublattice, 5-th next neighbor
      (12, (1, 3, 6), (1, 2, 1), 9),  # Next neighbor pairing, intra-sublattice, 6-th next neighbor
    ],
  )
  def test_getNeighborIndexFromRealSpaceIndex(
    self,
    realSpaceIndex: int,
    nNeighbors: tuple[int, ...],
    nSublatBasisMatrices: tuple[int, ...],
    expectedNeighborIndex: int,
  ):
    neighborIndex = SymmetryResolver.getNeighborIndexFromRealSpaceIndex(
      realSpaceIndex,
      nNeighbors,
      nSublatBasisMatrices,
    )
    assert expectedNeighborIndex == neighborIndex

  @staticmethod
  def __getShellResolver(
    shell: int, cacheDir: str | None = None, spinBasisScale: sp.Expr = sp.S(1), labelSuffix: str = ""
  ):
    spinBasis = BasisMatricesFactory.getSpinBasis(SpinMode.BOTH)
    spinBasis.basisMatrices[:] = [matrix * spinBasisScale for matrix in spinBasis.basisMatrices]
    spinBasis.basisLabels[:] = [label + labelSuffix for label in spinBasis.basisLabels]
    orbBasis = BasisMatricesFactory.getOrbBasis(OrbitalMode.SYMMETRIC)
    sublatBasis = BasisMatricesFactory.getSublatticeBasis(SublatticeMode.SYMMETRIC_SIMPLIFIED, 3)
    realSpaceBasis, nNeighbors, nSublatBasisMatrices = RealSpaceAssembler.getRealSpaceBasis(sublatBasis, shells=[shell])
    bases = [spinBasis, realSpaceBasis, orbBasis]
    symResolver = SymmetryResolver(
      c3MatrixRepresentationsList=[basis.c3 for basis in bases],
      sv1MatrixRepresentationsList=[basis.sV1 for basis in bases],
      particleExchangeRepresentationsList=[basis.exchange for basis in bases],
      basisMatricesList=[basis.basisMatrices for basis in bases],
      basisLabelsList=[basis.basisLabels for basis in bases],
      cacheDir=cacheDir,
    )
    return symResolver, nNeighbors, nSublatBasisMatrices

  @staticmethod
  def __runPipeline(symResolver: SymmetryResolver, nNeighbors, nSublatBasisMatrices):
    eigenvectors = symResolver.antisymmetrizeProjectionEigenvectors(symResolver.getProjectionsEigenvectors())
    pairingMatricesIrDict = symResolver.getRealSpaceIrreducibleRepresentationsPairingMatrices(
      eigenvectors, nNeighbors, nSublatBasisMatrices, realSpaceSubmodulePosition=1
    )
    decompositionDf = symResolver.getPairingMatricesDecomposition(pairingMatricesIrDict)
    return eigenvectors, pairingMatricesIrDict, decompositionDf

  def test_cache_reusesResults(self, tmp_path, monkeypatch):
    cacheDir = str(tmp_path)
    eigenvectors, pairingMatricesIrDict, decompositionDf = self.__runPipeline(*self.__getShellResolver(0, cacheDir))
    for name in [
      "projection_matrices",
      "projection_eigenvectors",
      "antisymmetrized_eigenvectors",
      "pairing_matrices",
      "pairing_matrices_decomposition",
    ]:
      assert len(os.listdir(os.path.join(cacheDir, name))) == 1

    # A new object with the same input has to take everything from the cache
    def fail(*args, **kwargs):
      pytest.fail("Cached result recomputed")

    for method in [
      "__computeProjectionMatrices",
      "__computeProjectionsEigenvectors",
      "__computeAntisymmetrizedEigenvectors",
      "__computePairingMatrices",
      "__computePairingMatricesDecomposition",
    ]:
      monkeypatch.setattr(SymmetryResolver, f"_SymmetryResolver{method}", fail)
    cachedEigenvectors, cachedPairingMatricesIrDict, cachedDecompositionDf = self.__runPipeline(
      *self.__getShellResolver(0, cacheDir)
    )
    assert cachedEigenvectors == eigenvectors
    assert cachedPairingMatricesIrDict == pairingMatricesIrDict
    assert cachedDecompositionDf.equals(decompositionDf)

  def test_cache_labelsTakenFromResolver(self, tmp_path):
    # Shells with identical representations share the cached decomposition, but not the labels
    cacheDir = str(tmp_path)
    *_, decompositionDf = self.__runPipeline(*self.__getShellResolver(0, cacheDir))
    *_, relabeledDecompositionDf = self.__runPipeline(*self.__getShellResolver(0, cacheDir, labelSuffix="'"))
    assert len(os.listdir(os.path.join(cacheDir, "pairing_matrices_decomposition"))) == 1
    for components, relabeledComponents in zip(
      decompositionDf["basisComponents"], relabeledDecompositionDf["basisComponents"]
    ):
      assert [value for value, _ in components] == [value for value, _ in relabeledComponents]
      assert [labels[0] + "'" for _, labels in components] == [labels[0] for _, labels in relabeledComponents]

  def test_cache_basisMatricesInKey(self, tmp_path):
    # Basis matrices do not change the representations, but they change the pairing matrices
    cacheDir = str(tmp_path)
    _, pairingMatricesIrDict, _ = self.__runPipeline(*self.__getShellResolver(0, cacheDir))
    _, scaledPairingMatricesIrDict, _ = self.__runPipeline(*self.__getShellResolver(0, cacheDir, spinBasisScale=2))
    assert len(os.listdir(os.path.join(cacheDir, "projection_eigenvectors"))) == 1
    assert len(os.listdir(os.path.join(cacheDir, "pairing_matrices"))) == 2
    for irrep, pairingMatrices in pairingMatricesIrDict.items():
      for deltaList, scaledDeltaList in zip(pairingMatrices, scaledPairingMatricesIrDict[irrep]):
        assert all(2 * delta == scaledDelta for delta, scaledDelta in zip(deltaList, scaledDeltaList))

  def test_getEigenvectorBasisComponents_neighborIndex(self):
    # Shell r=1 (3 pairing vectors): sigma_0 alpha^+ with a different orbital pair on every pairing vector,
    # as in the first A_1 eigenvector of this shell.
    symResolver, nNeighbors, nSublatBasisMatrices = self.__getShellResolver(1)
    spinLabels, realSpaceLabels, orbLabels = symResolver.basisLabelsList
    nBasisMatrices = tuple(len(labels) for labels in symResolver.basisLabelsList)

    orbitalsPerNeighbor = [("d_{zx}", "d_{xy}"), ("d_{yz}", "d_{xy}"), ("d_{yz}", "d_{zx}")]
    expectedLabels = []
    vector = sp.zeros(math.prod(nBasisMatrices), 1)
    for k, orbitals in enumerate(orbitalsPerNeighbor):
      realSpaceLabel = rf"\alpha^+\vec{{\delta}}^{{({k + 1})}}_{{r=1}}"
      expectedLabels.append({("\\sigma_0", realSpaceLabel, orbital) for orbital in orbitals})
      for orbital in orbitals:
        indices = (spinLabels.index("\\sigma_0"), realSpaceLabels.index(realSpaceLabel), orbLabels.index(orbital))
        vector[indices[0] * nBasisMatrices[1] * nBasisMatrices[2] + indices[1] * nBasisMatrices[2] + indices[2]] = 1

    matrices = symResolver.matricizeIrrepEigenvector(vector, 1, nNeighbors, nSublatBasisMatrices)
    for k, matrix in enumerate(matrices):
      _, values, labels = symResolver.getEigenvectorBasisComponents(
        matrix,
        neighborIndex=k,
        realSpaceSubmodulePosition=1,
        nNeighbors=nNeighbors,
        nSublatBasisMatrices=nSublatBasisMatrices,
      )
      assert set(labels) == expectedLabels[k]
      assert all(sp.Eq(value, 1) for value in values)  # orthonormal basis: coefficients of the vector

      # Without neighborIndex the pairing vector cannot be resolved: every one of the 3 is attributed.
      _, _, labelsAllNeighbors = symResolver.getEigenvectorBasisComponents(matrix)
      assert len(labelsAllNeighbors) == 3 * len(expectedLabels[k])

  def test_getEigenvectorBasisComponents_neighborIndexRequiresDimensions(self):
    symResolver, _, _ = self.__getShellResolver(0)
    with pytest.raises(Exception):
      symResolver.getEigenvectorBasisComponents(sp.zeros(18, 18), neighborIndex=0)
