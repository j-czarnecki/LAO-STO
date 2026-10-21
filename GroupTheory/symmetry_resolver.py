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
import math

import numpy as np
import sympy as sp

try:
  from IPython.display import display
except ImportError:
  display = print


# caution: path[0] is reserved for script path (or '' in REPL)
from sympy.physics.quantum import TensorProduct

import GroupTheory.operator_properties as operator_properties
from Analyzer.DataHandlers.data_transformer import DataTransformer
from GroupTheory.group_generators import C3vGenerator
from GroupTheory.particle_exchange import ParticleExchangeOperatorClass
from GroupTheory.symbolic_symmetry_projector import SymbolicSymmetryProjectorClass

logger = logging.getLogger(__name__)


class SymmetryResolver:
  def __init__(
    self,
    c3MatrixRepresentationsList: list[sp.Matrix],
    sv1MatrixRepresentationsList: list[sp.Matrix],
    particleExchangeRepresentationsList: list[sp.Matrix],
    basisMatricesList: list[list[sp.Matrix]],
    basisLabelsList: list[list[str]],
  ):
    """
    XXXXXXXXXXXXXX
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

    self.kx, self.ky = sp.symbols("k_x k_y", real=True)

    logger.debug("Intialized SymmetryResolver")

  def getProjectionsEigenvectors(self) -> dict[str, list[tuple[int, int, list[sp.Matrix]]]]:
    """
    Solve eigenproblem for projection operators and return set of eigenvectors corresponding
    to eigenvalues 1 (projected states) for each irreducible representation.
    """

    c3Total = TensorProduct(*self.c3MatrixRepresentationsList)
    sV1Total = TensorProduct(*self.sv1MatrixRepresentationsList)

    c3vGroup = C3vGenerator(c3Total, sV1Total)

    projector = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )
    # Save projection matrices for later use
    projectionMatrices = projector.getProjectionOperators(c3vGroup.getOperationsDict())
    multiplicities = projector.getMultiplicities(c3vGroup.getOperationsDict())
    for irrep in multiplicities:
      logger.info(f"N({irrep}) = {multiplicities[irrep]}")
    eigenproblem = projector.getDiagonalizedProjections(projectionMatrices)
    eigenproblem = projector.filterOutProjections(eigenproblem)
    eigenproblem = projector.getOrthonormalizedProjectionsEigenproblemSolutions(eigenproblem)
    return eigenproblem

  def antisymmetrizeProjectionEigenvectors(
    self,
    eigenvecs: dict[str, list[tuple[int, int, list[sp.Matrix]]]],
  ) -> dict[str, list[sp.Matrix]]:
    particleExchangeOperator = ParticleExchangeOperatorClass(
      sp.Matrix(TensorProduct(*self.particleExchangeRepresentationsList))
    )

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

  def getRealSpaceIrreducibleRepresentationsPairingMatrices(
    self,
    eigenvectors: dict[str, list[sp.Matrix]],
    nNeighbors: tuple[int, ...],
    nSublatBasisMatrices: tuple[int, ...],
    realSpaceSubmodulePosition: int = 1,
  ) -> dict[str, list[sp.Matrix]]:
    pairingMatricesIrDict: dict[str, list[sp.Matrix]] = {}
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

  def checkIrrepsOrthonormality(
    self,
    pairingMatricesIrDict: dict[str, list[sp.Matrix]],
  ) -> bool:
    checkPassed = True
    # Check that basis functions from different irreps are orthogonal
    for n_ir, irrep_n in enumerate(pairingMatricesIrDict.keys()):
      for m_ir, irrep_m in enumerate(pairingMatricesIrDict.keys()):
        if n_ir != m_ir:
          pairing_matrices_n = pairingMatricesIrDict[irrep_n]
          pairing_matrices_m = pairingMatricesIrDict[irrep_m]

          for i_n, delta_list_n in enumerate(pairing_matrices_n):
            for j_m, delta_list_m in enumerate(pairing_matrices_m):
              projection = 0
              for ii_n, delta_n in enumerate(delta_list_n):
                delta_m = delta_list_m[ii_n]
                projection += (
                  delta_n.H * delta_m
                ).trace()  # Frobenius inner product (elementwise matrix multiplication)
              if i_n != j_m and not np.isclose(projection, 0):
                logger.warning(f"Irrep_n: {irrep_n}, irrep_m: {irrep_m}")
                logger.warning(f"Projection value error for i_n: {i_n} and j_m: {j_m}: {projection}")
                checkPassed = False
              if (i_n == j_m) and (irrep_n == irrep_m) and (not np.isclose(projection, 1)):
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
  ):
    nBasisMatricesPerDegreeOfFreedom = tuple([len(basisMatrices) for basisMatrices in self.basisMatricesList])
    nBasisMatrixCombinations = math.prod(nBasisMatricesPerDegreeOfFreedom)

    nonzeroContributions = []
    nonzeroContributionsValues = []
    nonzeroContributionsLabels = []

    for n in range(nBasisMatrixCombinations):
      degreeOfFreedomIndices = self.getDegreeOfFreedomIndices(n, nBasisMatricesPerDegreeOfFreedom)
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

  def getReciprocalSpaceMatrix(
    self,
    realSpaceMatrices: list[sp.Matrix],
    nSpins: int,
    nOrbitals: int,
    nSublats: int,
  ) -> sp.Matrix:
    k1 = self.ky
    k2 = sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky
    k3 = -sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky
    nearestReiprocalBasis = [k1, k2, k3]

    k1Next = sp.sqrt(3) * self.kx
    k2Next = sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky
    k3Next = -sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky
    nextReciprocalBasis = [k1Next, k2Next, k3Next, -k1Next, -k2Next, -k3Next]

    # Assume that we always have only onsite, nearest and next nearest neighbors.
    onsiteGammaMatrices = [realSpaceMatrices[0]]
    nearestGammaMatrices = realSpaceMatrices[1:4]
    nextGammaMatrices = realSpaceMatrices[4:]

    matrixDim = sp.shape(onsiteGammaMatrices[0])[0]
    gammaReciprocal: sp.Matrix = sp.Matrix.zeros(matrixDim)

    # Onsite pairing
    for matrix in onsiteGammaMatrices:
      gammaReciprocal += matrix

    # Nearest pairing
    for i, matrix in enumerate(nearestGammaMatrices):
      for iMatrix in range(matrixDim):
        for jMatrix in range(matrixDim):
          _, iSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(iMatrix, nSpins, nOrbitals, nSublats)
          _, jSublatIndex, _ = DataTransformer.getDegreesOfFreedomFromIndex(jMatrix, nSpins, nOrbitals, nSublats)

          if jSublatIndex > iSublatIndex:
            gammaReciprocal[iMatrix, jMatrix] += matrix[iMatrix, jMatrix] * sp.exp(sp.I * nearestReiprocalBasis[i])
          elif jSublatIndex < iSublatIndex:
            gammaReciprocal[iMatrix, jMatrix] += matrix[iMatrix, jMatrix] * sp.exp(-sp.I * nearestReiprocalBasis[i])

    # Next pairing
    for i, matrix in enumerate(nextGammaMatrices):
      gammaReciprocal += matrix * sp.exp(sp.I * nextReciprocalBasis[i])

    return gammaReciprocal

  # TODO: Reconsider the logic of this function. Particularly, at what level this check should be performed to optimize for performance.
  def isProjectorProperEigenvector(self, irrep: str, vector: sp.Matrix) -> bool:
    c3Total = TensorProduct(*self.c3MatrixRepresentationsList)
    sV1Total = TensorProduct(*self.sv1MatrixRepresentationsList)

    c3vGroup = C3vGenerator(c3Total, sV1Total)

    symmetryResolver = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )
    # Save projection matrices for later use
    projectionMatrices = symmetryResolver.getProjectionOperators(c3vGroup.getOperationsDict())

    projector = projectionMatrices[irrep]
    result = projector * vector
    difference = sp.simplify(vector - result)
    return sp.zeros(*sp.shape(difference)) == difference

  def isExchangeAntisymmetricEigenvector(self, vector: sp.Matrix) -> bool:
    particleExchangeOperator = ParticleExchangeOperatorClass(
      sp.Matrix(TensorProduct(*self.particleExchangeRepresentationsList))
    )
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
