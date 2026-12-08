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

import hashlib
import logging
import math
import os
import pickle
import tempfile
from collections.abc import Callable
from typing import Any

import numpy as np
import pandas as pd
import sympy as sp

try:
  from IPython.display import display
except ImportError:
  display = print


# caution: path[0] is reserved for script path (or '' in REPL)
from sympy.physics.quantum import TensorProduct
from sympy.printing import latex

import GroupTheory.operator_properties as operator_properties
from Analyzer.DataHandlers.data_transformer import DataTransformer
from GroupTheory.basis_matrices import NeighborMode
from GroupTheory.group_generators import C3vGenerator
from GroupTheory.particle_exchange import ParticleExchangeOperatorClass
from GroupTheory.symbolic_symmetry_projector import SymbolicSymmetryProjectorClass
from Lattice.neighbours_generator import NeighboursGenerator

logger = logging.getLogger(__name__)

# Results of the symbolic computations are cached on disk, keyed by everything they depend on (representation
# matrices, basis matrices, method arguments). Increase CACHE_VERSION whenever the algorithms producing cached results
# change, so that results computed by an older version are not loaded.
CACHE_VERSION = 1
DEFAULT_CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".cache")


class SymmetryResolver:
  def __init__(
    self,
    c3MatrixRepresentationsList: list[sp.Matrix],
    sv1MatrixRepresentationsList: list[sp.Matrix],
    particleExchangeRepresentationsList: list[sp.Matrix],
    basisMatricesList: list[list[sp.Matrix]],
    basisLabelsList: list[list[str]],
    cacheDir: str | None = DEFAULT_CACHE_DIR,
  ):
    """
    XXXXXXXXXXXXXX

    cacheDir: str | None
      Directory of the on-disk cache of projection matrices, projector eigenvectors, antisymmetrized eigenvectors,
      pairing matrices and their basis-matrix decompositions. None disables the on-disk cache.
    """

    if not self.__isRepresentationsListCoherentWithBasisMatrices(
      c3MatrixRepresentationsList,
      sv1MatrixRepresentationsList,
      particleExchangeRepresentationsList,
      basisMatricesList,
    ):
      raise Exception("Input parameters mismatch in SymmetryResolver")

    self.c3MatrixRepresentationsList: list[sp.Matrix] = c3MatrixRepresentationsList
    self.sv1MatrixRepresentationsList: list[sp.Matrix] = sv1MatrixRepresentationsList
    self.particleExchangeRepresentationsList: list[sp.Matrix] = particleExchangeRepresentationsList
    self.basisMatricesList: list[list[sp.Matrix]] = basisMatricesList
    self.basisLabelsList: list[list[str]] = basisLabelsList
    self.cacheDir: str | None = cacheDir

    # Kept in memory once computed: used for every eigenvector check
    self.__projectionMatrices: dict[str, sp.Matrix] | None = None
    self.__exchangeOperator: ParticleExchangeOperatorClass | None = None

    self.kx, self.ky = sp.symbols("k_x k_y", real=True)

    logger.debug("Intialized SymmetryResolver")

  """ ---------------------------------------------------------------------------------- """
  """ ---------------------------- Interface methods ----------------------------------- """
  """ ---------------------------------------------------------------------------------- """

  def getProjectionMatrices(self) -> dict[str, sp.Matrix]:
    """
    Projection operators onto every irrep in the tensor-product space. Computed once per object and cached on disk.
    """
    if self.__projectionMatrices is None:
      self.__projectionMatrices = self.__getCached(
        "projection_matrices",
        [
          self.__getMatricesKey(self.c3MatrixRepresentationsList),
          self.__getMatricesKey(self.sv1MatrixRepresentationsList),
        ],
        self.__computeProjectionMatrices,
      )
    return self.__projectionMatrices

  def getProjectionsEigenvectors(self) -> dict[str, list[tuple[int, int, list[sp.Matrix]]]]:
    """
    Solve eigenproblem for projection operators and return set of eigenvectors corresponding
    to eigenvalues 1 (projected states) for each irreducible representation.
    """

    return self.__getCached(
      "projection_eigenvectors",
      [
        self.__getMatricesKey(self.c3MatrixRepresentationsList),
        self.__getMatricesKey(self.sv1MatrixRepresentationsList),
      ],
      self.__computeProjectionsEigenvectors,
    )

  def antisymmetrizeProjectionEigenvectors(
    self,
    eigenvecs: dict[str, list[tuple[int, int, list[sp.Matrix]]]],
  ) -> dict[str, list[sp.Matrix]]:
    keyParts = [self.__getMatricesKey(self.particleExchangeRepresentationsList)]
    for irrep, solutions in eigenvecs.items():
      for eigval, multiplicity, vectors in solutions:
        keyParts.append(f"{irrep}:{sp.srepr(eigval)}:{multiplicity}:{self.__getMatricesKey(vectors, simplify=False)}")
    return self.__getCached(
      "antisymmetrized_eigenvectors", keyParts, lambda: self.__computeAntisymmetrizedEigenvectors(eigenvecs)
    )

  def getRealSpaceIrreducibleRepresentationsPairingMatrices(
    self,
    eigenvectors: dict[str, list[sp.Matrix]],
    nNeighbors: tuple[int, ...],
    nSublatBasisMatrices: tuple[int, ...],
    realSpaceSubmodulePosition: int = 1,
  ) -> dict[str, list[list[sp.Matrix]]]:
    keyParts = [
      self.__getMatricesKey(self.c3MatrixRepresentationsList),
      self.__getMatricesKey(self.sv1MatrixRepresentationsList),
      self.__getMatricesKey(self.particleExchangeRepresentationsList),
      *[self.__getMatricesKey(basisMatrices) for basisMatrices in self.basisMatricesList],
      f"{tuple(nNeighbors)}:{tuple(nSublatBasisMatrices)}:{realSpaceSubmodulePosition}",
      *[f"{irrep}:{self.__getMatricesKey(vectors, simplify=False)}" for irrep, vectors in eigenvectors.items()],
    ]
    return self.__getCached(
      "pairing_matrices",
      keyParts,
      lambda: self.__computePairingMatrices(eigenvectors, nNeighbors, nSublatBasisMatrices, realSpaceSubmodulePosition),
    )

  def checkIrrepsOrthonormality(
    self,
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]],
  ) -> bool:
    checkPassed = True
    # Check that all basis functions are orthonormal
    for n_ir, irrep_n in enumerate(pairingMatricesIrDict.keys()):
      for m_ir, irrep_m in enumerate(pairingMatricesIrDict.keys()):
        if m_ir < n_ir:
          continue
        pairing_matrices_n = pairingMatricesIrDict[irrep_n]
        pairing_matrices_m = pairingMatricesIrDict[irrep_m]

        for i_n, delta_list_n in enumerate(pairing_matrices_n):
          for j_m, delta_list_m in enumerate(pairing_matrices_m):
            # Within the same irrep the Gram matrix is Hermitian, so only j_m >= i_n is checked.
            # Between different irreps all pairs (i_n, j_m) are independent and have to be checked.
            if (m_ir == n_ir) and (j_m < i_n):
              continue
            projection = sp.S(0)
            for ii_n, delta_n in enumerate(delta_list_n):
              delta_m = delta_list_m[ii_n]
              projection += (delta_n.H * delta_m).trace()  # Frobenius inner product (elementwise matrix multiplication)
            # Accumulated exactly, compared numerically: deciding symbolically that an expression vanishes requires
            # sp.simplify for every pair, which is slow and not always conclusive.
            projection = complex(sp.N(projection))
            if n_ir != m_ir:
              if not np.isclose(projection, 0):
                logger.warning(f"Irrep_n: {irrep_n}, irrep_m: {irrep_m}")
                logger.warning(f"Projection value error for i_n: {i_n} and j_m: {j_m}: {projection}")
                checkPassed = False
            else:
              if (i_n != j_m) and (not np.isclose(projection, 0)):
                logger.warning(f"Irrep_n: {irrep_n}, irrep_m: {irrep_m}")
                logger.warning(f"Projection value error for i_n: {i_n} and j_m: {j_m}: {projection}")
                checkPassed = False
              elif (i_n == j_m) and (not np.isclose(projection, 1)):
                logger.warning(f"Irrep_n: {irrep_n}, irrep_m: {irrep_m}")
                logger.warning(f"Projection value error for i_n: {i_n} and j_m: {j_m}: {projection}")
                checkPassed = False

    return checkPassed

  def matricizeIrrepEigenvector(
    self,
    eigenvector: sp.Matrix,
    realSpaceSubmodulePosition: int | None = None,
    nNeighbors: tuple[int, ...] | None = None,
    nSublatBasisMatrices: tuple[int, ...] | None = None,
  ) -> list[sp.Matrix]:
    """
    Given an eigenvector of symmetry projector operators in real space,
    transforms it into a list of pairing matrices in real space.

    Parameters:
    eigenvector: sp.Matrix
      1D eigenvector of projection operator in real space.

    Returns:
    irrepMatrixAntisymmetrized: sp.Matrix
      2D pairing matrix in reciprocal space.
    """

    if (realSpaceSubmodulePosition is not None) and ((nNeighbors is None) or (nSublatBasisMatrices is None)):
      raise Exception("If last degree of freedom is real space, number of neighbors has to be specified.")

    if (realSpaceSubmodulePosition is not None) and (len(nNeighbors) != len(nSublatBasisMatrices)):
      raise Exception(
        f"Lengths of nNeighbors and nSublatBasisMatrices must match, but are {len(nNeighbors)} and {len(nSublatBasisMatrices)}"
      )

    nBasisMatricesPerDegreeOfFreedom = tuple([len(basisMatrices) for basisMatrices in self.basisMatricesList])

    nTotalNeighbors = 1
    if realSpaceSubmodulePosition is not None:
      nTotalNeighbors = int(math.fsum(nNeighbors))
    basisMatricesPerNeighbor = [None for _ in range(nTotalNeighbors)]

    for i in range(sp.shape(eigenvector)[0]):
      eigvecElem = eigenvector[i]
      degreeOfFreedomIndices = self.getDegreeOfFreedomIndices(i, nBasisMatricesPerDegreeOfFreedom)
      basisMatrices = []
      for j in range(len(degreeOfFreedomIndices)):
        basisMatrices.append(self.basisMatricesList[j][degreeOfFreedomIndices[j]])
      totalBasisMatrix = TensorProduct(*basisMatrices)
      totalBasisMatrix *= eigvecElem
      if realSpaceSubmodulePosition is not None:
        neighborIndex = self.getNeighborIndexFromRealSpaceIndex(
          degreeOfFreedomIndices[realSpaceSubmodulePosition], nNeighbors, nSublatBasisMatrices
        )
        if basisMatricesPerNeighbor[neighborIndex] is None:
          basisMatricesPerNeighbor[neighborIndex] = totalBasisMatrix
        else:
          basisMatricesPerNeighbor[neighborIndex] += totalBasisMatrix
      else:
        if basisMatricesPerNeighbor[0] is None:
          basisMatricesPerNeighbor[0] = totalBasisMatrix
        else:
          basisMatricesPerNeighbor[0] += totalBasisMatrix

    return basisMatricesPerNeighbor

  def getEigenvectorBasisComponents(
    self,
    projectionEigenvectorMatricized: sp.Matrix,
    neighborIndex: int | None = None,
    realSpaceSubmodulePosition: int | None = None,
    nNeighbors: tuple[int, ...] | None = None,
    nSublatBasisMatrices: tuple[int, ...] | None = None,
  ):
    """
    Decomposes a matricized pairing matrix into the tensor-product basis matrices.

    Parameters:
    projectionEigenvectorMatricized: sp.Matrix
      Pairing matrix of a single pairing vector, i.e. one element of the list returned by matricizeIrrepEigenvector.
    neighborIndex: int | None
      Index of the pairing vector the matrix belongs to (its position in the list returned by
      matricizeIrrepEigenvector). Once matricized, real-space basis matrices of different pairing vectors are
      identical (only the sublattice matrix is left), so without this index the matrix is attributed to the basis
      matrices of every pairing vector. If given, only basis matrices of this pairing vector are considered.
      Requires realSpaceSubmodulePosition, nNeighbors and nSublatBasisMatrices, as in matricizeIrrepEigenvector.
    """

    if (neighborIndex is not None) and (
      (realSpaceSubmodulePosition is None) or (nNeighbors is None) or (nSublatBasisMatrices is None)
    ):
      raise Exception(
        "If neighborIndex is specified, realSpaceSubmodulePosition, nNeighbors and nSublatBasisMatrices have to be "
        "specified too."
      )

    nBasisMatricesPerDegreeOfFreedom = tuple([len(basisMatrices) for basisMatrices in self.basisMatricesList])
    nBasisMatrixCombinations = math.prod(nBasisMatricesPerDegreeOfFreedom)

    nonzeroContributions = []
    nonzeroContributionsValues = []
    nonzeroContributionsLabels = []

    for n in range(nBasisMatrixCombinations):
      degreeOfFreedomIndices = self.getDegreeOfFreedomIndices(n, nBasisMatricesPerDegreeOfFreedom)
      if neighborIndex is not None:
        basisMatrixNeighborIndex = self.getNeighborIndexFromRealSpaceIndex(
          degreeOfFreedomIndices[realSpaceSubmodulePosition], nNeighbors, nSublatBasisMatrices
        )
        if basisMatrixNeighborIndex != neighborIndex:
          continue
      basisMatrices = []
      basisLabels = []
      for j in range(len(degreeOfFreedomIndices)):
        basisMatrices.append(self.basisMatricesList[j][degreeOfFreedomIndices[j]])
        basisLabels.append(self.basisLabelsList[j][degreeOfFreedomIndices[j]])
      totalBasisMatrix: sp.Matrix = TensorProduct(*basisMatrices)

      contribution = sp.simplify((totalBasisMatrix.H * projectionEigenvectorMatricized).trace())
      if not sp.Eq(contribution, sp.S(0)):
        nonzeroContributions.append(degreeOfFreedomIndices)
        nonzeroContributionsValues.append(contribution)
        nonzeroContributionsLabels.append(tuple(basisLabels))

    return nonzeroContributions, nonzeroContributionsValues, nonzeroContributionsLabels

  def getPairingMatricesDecomposition(
    self,
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]],
    realSpaceSubmodulePosition: int = 1,
  ) -> pd.DataFrame:
    """
    Decomposes every symmetry-resolved pairing matrix of a single coordination shell into the tensor-product basis
    matrices. Independent of the pairing amplitudes, merge the result with the output of
    DataTransformer.transformRawGammaDataframeToSymmetryResolved on the 'symmetry' column.
    The decomposition is cached without labels, labels are taken from basisLabelsList of this object.

    Parameters:
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]]
      Output of getRealSpaceIrreducibleRepresentationsPairingMatrices for a single shell.
    realSpaceSubmodulePosition: int
      Position of the real-space (sublattice, pairing vector) degree of freedom in the tensor product.

    Returns:
    pd.DataFrame with one row per pairing matrix and columns
      symmetry: name, as in DataTransformer.transformRawGammaDataframeToSymmetryResolved,
      irrep: irreducible representation,
      basisComponents: list of (coefficient, labels of the basis matrices per degree of freedom), in the order of the
        eigenvector components,
      basisMatricesLabel: LaTeX label of the decomposition.
    """
    keyParts = [
      *[self.__getMatricesKey(basisMatrices) for basisMatrices in self.basisMatricesList],
      str(realSpaceSubmodulePosition),
    ]
    for irrep, pairingMatrices in pairingMatricesIrDict.items():
      for deltaList in pairingMatrices:
        keyParts.append(f"{irrep}:{self.__getMatricesKey(deltaList, simplify=False)}")
    decomposition = self.__getCached(
      "pairing_matrices_decomposition",
      keyParts,
      lambda: self.__computePairingMatricesDecomposition(pairingMatricesIrDict, realSpaceSubmodulePosition),
    )

    rows: list[dict] = []
    for irrep, i, components in decomposition:
      basisComponents = [
        (value, tuple(self.basisLabelsList[d][index] for d, index in enumerate(indices)))
        for indices, value in components
      ]
      rows.append({
        "symmetry": DataTransformer.getSymmetryName(irrep, i),
        "irrep": irrep,
        "basisComponents": basisComponents,
        "basisMatricesLabel": SymmetryResolver.__getComponentsLabel(basisComponents),
      })
    return pd.DataFrame(rows)

  def getReciprocalSpaceMatrix(
    self,
    realSpaceMatrices: list[sp.Matrix],
    shell: NeighborMode | int,
    nSpins: int,
    nOrbitals: int,
    nSublats: int,
  ) -> sp.Matrix:
    """
    Fourier transforms pairing matrices of a single coordination shell to reciprocal space,
    consistently with COMPUTE_SC: element (i, j) of the k-th matrix acquires the phase exp(i k * r), where r is the
    k-th pairing vector of the shell for sublattice classes c = (sublattice_j - sublattice_i) mod 3 equal to 0 or 2,
    and minus the k-th pairing vector for c = 1. Elements whose sublattice class does not belong to the shell vanish.

    Parameters:
    realSpaceMatrices: list[sp.Matrix]
      One matrix per pairing vector of the shell, see DataTransformer.transformGammaDataframeToSympyMatrices.
    shell: NeighborMode | int
      Number of the coordination shell (0: onsite, 1: nearest, 2: next-nearest, ...).
    """
    shellIndex = shell.value if isinstance(shell, NeighborMode) else shell
    shellInfo = NeighboursGenerator().getShell(shellIndex)

    if len(realSpaceMatrices) != len(shellInfo.vectors):
      raise ValueError(
        f"Got {len(realSpaceMatrices)} matrices, but shell r={shellInfo.index} has {len(shellInfo.vectors)} pairing vectors."
      )

    kVector = sp.Matrix([self.kx, self.ky])
    phases = [vector.dot(kVector) for vector in shellInfo.vectors]

    matrixDim = sp.shape(realSpaceMatrices[0])[0]
    gammaReciprocal: sp.Matrix = sp.Matrix.zeros(matrixDim)

    for iMatrix in range(matrixDim):
      _, iSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(iMatrix + 1, nSpins, nOrbitals, nSublats)
      for jMatrix in range(matrixDim):
        _, jSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(jMatrix + 1, nSpins, nOrbitals, nSublats)

        sublatticeClass = (jSublatIndex - iSublatIndex) % 3
        if sublatticeClass not in shellInfo.fortranIndices:
          continue
        sign = -1 if sublatticeClass == 1 else 1
        for matrix, phase in zip(realSpaceMatrices, phases):
          gammaReciprocal[iMatrix, jMatrix] += matrix[iMatrix, jMatrix] * sp.exp(sp.I * sign * phase)

    return gammaReciprocal

  def isProjectorProperEigenvector(self, irrep: str, vector: sp.Matrix) -> bool:
    projector = self.getProjectionMatrices()[irrep]
    result = projector * vector
    difference = sp.simplify(vector - result)
    return sp.zeros(*sp.shape(difference)) == difference

  def isExchangeAntisymmetricEigenvector(self, vector: sp.Matrix) -> bool:
    particleExchangeOperator = self.__getExchangeOperator()
    result = particleExchangeOperator.particleExchangeOperatorMatrix * vector
    # Particle exchange should yield eigenvalues -1 so that
    # $\Epsilon \vec{v} = - \vec{v}$
    difference = sp.simplify(vector + result)
    return sp.zeros(*sp.shape(difference)) == difference

  @staticmethod
  def getDegreeOfFreedomIndices(
    vectorizedIndex: int, nBasisMatricesPerDegreeOfFreedom: tuple[int, ...]
  ) -> tuple[int, ...]:
    if len(nBasisMatricesPerDegreeOfFreedom) == 1:
      return (vectorizedIndex,)

    maxVectorLen = math.prod(nBasisMatricesPerDegreeOfFreedom)

    if vectorizedIndex > maxVectorLen - 1:
      raise Exception(
        f"vectorizedIndex is higher than expected: {vectorizedIndex}, for specified numbers of basis matrices: {nBasisMatricesPerDegreeOfFreedom}"
      )

    degreeOfFreedomIndices = []

    innerIndex = vectorizedIndex
    for nBasisMatrices in nBasisMatricesPerDegreeOfFreedom:
      maxVectorLen = maxVectorLen // nBasisMatrices
      index = innerIndex // maxVectorLen
      if index > nBasisMatrices - 1:
        raise Exception("Index higher than number of basis matrices")
      degreeOfFreedomIndices.append(innerIndex // maxVectorLen)
      innerIndex = innerIndex % maxVectorLen
    return tuple(degreeOfFreedomIndices)

  @staticmethod
  def getNeighborIndexFromRealSpaceIndex(
    realSpaceIndex: int,
    nNeighbors: tuple[int, ...],
    nSublatBasisMatrices: tuple[int, ...],
  ) -> int | None:
    # Check which neighbor type is that - onsite, nearest, next etc.
    indexAcc = 0
    for i in range(len(nNeighbors)):
      if realSpaceIndex < indexAcc + nNeighbors[i] * nSublatBasisMatrices[i]:
        indexNormalized = realSpaceIndex - indexAcc
        neighborIndexInThisType = indexNormalized % nNeighbors[i]
        nPreviousNeighbors = 0
        if i > 0:
          nPreviousNeighbors = int(math.fsum(nNeighbors[:i]))
        neighborIndexTotal = neighborIndexInThisType + nPreviousNeighbors
        return neighborIndexTotal
      else:
        indexAcc += nNeighbors[i] * nSublatBasisMatrices[i]
    return None

  """ ---------------------------------------------------------------------------------- """
  """ ---------------------------- Private methods ------------------------------------- """
  """ ---------------------------------------------------------------------------------- """

  def __computeProjectionMatrices(self) -> dict[str, sp.Matrix]:
    c3vGroup, projector = self.__getGroupAndProjector()
    return projector.getProjectionOperators(c3vGroup.getOperationsDict())

  def __computeProjectionsEigenvectors(self) -> dict[str, list[tuple[int, int, list[sp.Matrix]]]]:
    c3vGroup, projector = self.__getGroupAndProjector()
    multiplicities = projector.getMultiplicities(c3vGroup.getOperationsDict())
    for irrep in multiplicities:
      logger.info(f"N({irrep}) = {multiplicities[irrep]}")
    eigenproblem = projector.getDiagonalizedProjections(self.getProjectionMatrices())
    eigenproblem = projector.filterOutProjections(eigenproblem)
    eigenproblem = projector.getOrthonormalizedProjectionsEigenproblemSolutions(eigenproblem)
    return eigenproblem

  def __computeAntisymmetrizedEigenvectors(
    self,
    eigenvecs: dict[str, list[tuple[int, int, list[sp.Matrix]]]],
  ) -> dict[str, list[sp.Matrix]]:
    particleExchangeOperator = self.__getExchangeOperator()

    # Write particle swap operator in the basis of eigenvectors of projection operators
    irrepAntisymmetrizedBasisVectors: dict[str, list[sp.Matrix]] = {}
    for irrep, solutions in eigenvecs.items():
      logger.info(f"==== irrep = {irrep} ====")
      irrepDim = len(solutions[0][2])
      logger.debug(f"irrepDim: {irrepDim}")
      logger.debug("Orthonormalize projection eigenvectors")

      # We have to assume that by this time we are left only with eigenvectors of projection operators
      # that yield eigenvalue = 1.
      if len(solutions) != 1:
        raise Exception("Different eigenvalues present in the projection operators solutions")

      eigval, multiplicity, projectorEigvecs = solutions[0]
      if eigval != 1:
        raise Exception("Projector basis functions have to have eigenvalue 1")

      # Particle swap operator for given irrep
      particleSwapOperatorInIrrepBasis = operator_properties.transformOperatorToNewBasis(
        particleExchangeOperator.particleExchangeOperatorMatrix, projectorEigvecs
      )

      if not operator_properties.isInvolution(particleSwapOperatorInIrrepBasis):
        display(particleExchangeOperator.particleExchangeOperatorMatrix)
        display(particleSwapOperatorInIrrepBasis)
        raise Exception("Particle swap operator lost involution property in new basis")

      particleSwapEigvecs = particleSwapOperatorInIrrepBasis.eigenvects()

      # Pick only the subspace spanned by eigenvectors with $\lambda = -1$ - they obey Fermionic antisymmetry.
      antisymmetricSolutions = particleExchangeOperator.getFermionicEigenvectors(particleSwapEigvecs)

      if antisymmetricSolutions is None:
        irrepAntisymmetrizedBasisVectors[irrep] = []
        continue

      logger.debug("Orthonormalize particle swap eigenvectors")
      orthonormalParticleSwapSolutions = operator_properties.orthonormalizeEigvectsSolutions([antisymmetricSolutions])

      if len(orthonormalParticleSwapSolutions) != 1:
        raise Exception("Different eigenvalues present in the particle swap operators solutions")

      eigval, multiplicity, orthonormalParticleSwapEigvecs = orthonormalParticleSwapSolutions[0]
      if eigval != -1:
        raise Exception("Particle swap eigenvectors have to yield eigenvalue -1")

      # Now construct projection basis vectors such that they are:
      # 1) Stricly antisymmetric i.e. yield $\lambda = -1$ eigenvalue of particle exchange operator $\Epsilon$
      # 2) Orthonormal
      # 3) Yield eigenvalue $\lambda = 1$ of projection operator $P^{(\Gamma)}$

      newBasisVectorsList: list[sp.Matrix] = []
      for particleExchangeEigvec in orthonormalParticleSwapEigvecs:
        particleExchangeEigvec = particleExchangeEigvec.normalized()
        originalDim = sp.shape(particleExchangeOperator.particleExchangeOperatorMatrix)[0]
        newBasisVector = sp.zeros(originalDim, 1)
        for i, coeff in enumerate(particleExchangeEigvec):
          newBasisVector += coeff * projectorEigvecs[i]
        # logger.debug(f"Antisymmetric eigenvector:")
        # display(newBasisVector)
        newBasisVectorsList.append(newBasisVector)

      if not operator_properties.isBasisOrthonormal(newBasisVectorsList):
        raise Exception("Antisymmetrized combinations of eigenvectors are not orthonormal")

      irrepAntisymmetrizedBasisVectors[irrep] = newBasisVectorsList

    return irrepAntisymmetrizedBasisVectors

  def __computePairingMatrices(
    self,
    eigenvectors: dict[str, list[sp.Matrix]],
    nNeighbors: tuple[int, ...],
    nSublatBasisMatrices: tuple[int, ...],
    realSpaceSubmodulePosition: int,
  ) -> dict[str, list[list[sp.Matrix]]]:
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]] = {}
    for irrep, irEigvecs in eigenvectors.items():
      logger.debug(f" ######## irrep: {irrep} ########")
      irrepMatrices = []
      for v in irEigvecs:
        isProjectorCheckPassed = self.isProjectorProperEigenvector(irrep, v)
        isExchangeCheckPassed = self.isExchangeAntisymmetricEigenvector(v)
        if not isProjectorCheckPassed:
          raise Exception("Antisymmetrized eigenvector does not give eigenvalue 1 of projection operator")
        if not isExchangeCheckPassed:
          raise Exception("Antisymmetrized eigenvector does not give eigenvalue -1 of exchange operator")

        vMatrixList = self.matricizeIrrepEigenvector(
          v,
          realSpaceSubmodulePosition,
          nNeighbors,
          nSublatBasisMatrices,
        )

        nonzeroElem = False
        for matrix in vMatrixList:
          if not sp.Eq(matrix, sp.zeros(*sp.shape(matrix))):
            nonzeroElem = True
            break
        if nonzeroElem == False:
          logger.warning("Only zero matrices found in the list")
          continue

        irrepMatrices.append(vMatrixList)

      logger.debug(f"Number of deltas for irrep {irrep}: {len(irrepMatrices)}")
      pairingMatricesIrDict[irrep] = irrepMatrices
    return pairingMatricesIrDict

  def __computePairingMatricesDecomposition(
    self,
    pairingMatricesIrDict: dict[str, list[list[sp.Matrix]]],
    realSpaceSubmodulePosition: int,
  ) -> list[tuple[str, int, list[tuple[tuple[int, ...], sp.Expr]]]]:
    # Labels are not stored: shells with identical representations share the decomposition, but not the labels
    nRealSpaceBasisMatrices = len(self.basisMatricesList[realSpaceSubmodulePosition])

    decomposition = []
    for irrep, pairingMatrices in pairingMatricesIrDict.items():
      for i, deltaList in enumerate(pairingMatrices):
        nVectors = len(deltaList)
        if nRealSpaceBasisMatrices % nVectors != 0:
          raise ValueError(
            f"{nRealSpaceBasisMatrices} real-space basis matrices cannot be split into {nVectors} pairing vectors. "
            "pairingMatricesIrDict has to be built for the same single shell as this SymmetryResolver."
          )

        components: list[tuple[tuple[int, ...], sp.Expr]] = []
        for neighborIndex, delta in enumerate(deltaList):
          indices, values, _ = self.getEigenvectorBasisComponents(
            delta,
            neighborIndex=neighborIndex,
            realSpaceSubmodulePosition=realSpaceSubmodulePosition,
            nNeighbors=(nVectors,),
            nSublatBasisMatrices=(nRealSpaceBasisMatrices // nVectors,),
          )
          components.extend(zip(indices, values))
        # Degree-of-freedom indices in lexicographic order are the order of the eigenvector components
        components.sort(key=lambda component: component[0])
        decomposition.append((irrep, i, components))
    return decomposition

  @staticmethod
  def __getComponentsLabel(basisComponents: list[tuple[sp.Expr, tuple[str, ...]]]) -> str:
    """LaTeX label of a decomposition, e.g. $\\frac{\\sqrt{6}}{6} \\sigma_0 \\alpha d_{yz} - ...$."""
    if len(basisComponents) == 0:
      return "$0$"
    terms = []
    for coefficient, labels in basisComponents:
      sign = "-" if coefficient.could_extract_minus_sign() else "+"
      magnitude = -coefficient if sign == "-" else coefficient
      coefficientLabel = "" if sp.Eq(magnitude, 1) else f"{latex(magnitude)} "
      terms.append(f"{sign} {coefficientLabel}{' '.join(labels)}")
    label = " ".join(terms)
    label = label[2:] if label.startswith("+ ") else label
    return f"${label}$"

  def __getGroupAndProjector(self) -> tuple[C3vGenerator, SymbolicSymmetryProjectorClass]:
    c3Total = TensorProduct(*self.c3MatrixRepresentationsList)
    sV1Total = TensorProduct(*self.sv1MatrixRepresentationsList)
    c3vGroup = C3vGenerator(c3Total, sV1Total)
    projector = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )
    return c3vGroup, projector

  def __getExchangeOperator(self) -> ParticleExchangeOperatorClass:
    if self.__exchangeOperator is None:
      self.__exchangeOperator = ParticleExchangeOperatorClass(
        sp.Matrix(TensorProduct(*self.particleExchangeRepresentationsList))
      )
    return self.__exchangeOperator

  def __getCached(self, name: str, keyParts: list[str], compute: Callable[[], Any]) -> Any:
    """
    Returns the result of compute() from the on-disk cache if present, otherwise computes and stores it.
    The cache key is the hash of CACHE_VERSION, name and keyParts, which have to contain everything the result depends
    on.
    """
    if self.cacheDir is None:
      return compute()

    keyHash = hashlib.sha256("\n".join([f"version={CACHE_VERSION}", name, *keyParts]).encode()).hexdigest()
    directory = os.path.join(self.cacheDir, name)
    path = os.path.join(directory, f"{keyHash}.pkl")

    if os.path.exists(path):
      try:
        with open(path, "rb") as cacheFile:
          result = pickle.load(cacheFile)
        logger.info(f"Loaded {name} from cache {path}")
        return result
      except Exception as error:
        logger.warning(f"Could not load {path} ({error}), recomputing {name}")

    result = compute()

    # Written to a temporary file first, so that interrupted or parallel runs never leave a partial file behind
    os.makedirs(directory, exist_ok=True)
    fileDescriptor, temporaryPath = tempfile.mkstemp(dir=directory, suffix=".tmp")
    try:
      with os.fdopen(fileDescriptor, "wb") as cacheFile:
        pickle.dump(result, cacheFile)
      os.replace(temporaryPath, path)
      logger.info(f"Stored {name} in cache {path}")
    except Exception:
      if os.path.exists(temporaryPath):
        os.remove(temporaryPath)
      raise
    return result

  @staticmethod
  def __getMatricesKey(matrices: list[sp.Matrix], simplify: bool = True) -> str:
    """
    Exact text representation of a list of matrices: shape and nonzero entries (sp.srepr).
    With simplify, irrational entries are simplified first, so that equivalent forms of an entry give the same key.
    Used for representation and basis matrices; matrices computed by this class (eigenvectors, pairing matrices) are
    already in a deterministic form, and are far too large to be simplified entry by entry.
    """
    matrixKeys = []
    for matrix in matrices:
      entries = []
      for (i, j), value in sorted(sp.Matrix(matrix).todok().items()):
        if simplify and not value.is_Rational:
          value = sp.simplify(value)
        if value == 0:
          continue
        entries.append(f"{i},{j}:{sp.srepr(value)}")
      matrixKeys.append(f"{tuple(matrix.shape)}[{';'.join(entries)}]")
    return "|".join(matrixKeys)

  def __isRepresentationsListCoherentWithBasisMatrices(
    self,
    c3MatrixRepresentationsList: list[sp.Matrix],
    sv1MatrixRepresentationsList: list[sp.Matrix],
    particleExchangeRepresentationsList: list[sp.Matrix],
    basisMatricesList: list[list[sp.Matrix]],
  ) -> bool:
    """
    YYYYYYYY
    """

    if not (
      (len(c3MatrixRepresentationsList) == len(sv1MatrixRepresentationsList))
      and (len(c3MatrixRepresentationsList) == len(particleExchangeRepresentationsList))
      and (len(c3MatrixRepresentationsList) == len(basisMatricesList))
    ):
      logger.error(
        f"Input list length mismatch: (len(c3MatrixRepresentationsList) = {len(c3MatrixRepresentationsList)}, len(sv1MatrixRepresentationsList) = {len(sv1MatrixRepresentationsList)}, len(particleExchangeRepresentationsList) = {len(particleExchangeRepresentationsList)}, len(basisMatricesList) = {len(basisMatricesList)}"
      )
      return False

    for i, currentDegreeOfFreedomBasisMatrices in enumerate(basisMatricesList):
      # Assuming square matrices
      c3MatrixDim = sp.shape(c3MatrixRepresentationsList[i])[0]
      sv1MatrixDim = sp.shape(sv1MatrixRepresentationsList[i])[0]
      particleExchangeMatrixDim = sp.shape(particleExchangeRepresentationsList[i])[0]
      nBasisMatrices = len(currentDegreeOfFreedomBasisMatrices)

      if not (
        c3MatrixDim == sv1MatrixDim and c3MatrixDim == particleExchangeMatrixDim and c3MatrixDim == nBasisMatrices
      ):
        logger.error(
          f"Matrix representation size mismatch: c3MatrixDim = {c3MatrixDim}, sv1MatrixDim = {sv1MatrixDim}, particleExchangeMatrixDim = {particleExchangeMatrixDim}, nBasisMatrices = {nBasisMatrices}"
        )
        return False

    return True
