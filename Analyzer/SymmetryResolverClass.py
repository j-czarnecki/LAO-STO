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
import sys

import sympy as sp
import numpy as np
import pandas as pd
from scipy import integrate

# caution: path[0] is reserved for script path (or '' in REPL)
from GroupTheory.GroupGeneratorsClass import C3vGenerator
from GroupTheory.SymbolicSymmetryProjectorClass import SymbolicSymmetryProjectorClass
from sympy.physics.quantum import TensorProduct

logger = logging.getLogger(__name__)


class SymmetryResolver:
  def __init__(self, nSublats: int = 2):
    """
    Parameters
    ----------
    nSublats : int
      Number of sublattices in the system
    """
    self.nSublats: int = nSublats

    # Real-space submodule
    # On-site pairing
    self.c3Onsite: sp.Matrix
    self.sV1Onsite: sp.Matrix
    # Nearest-neighbours pairing
    self.c3Nearest: sp.Matrix
    self.sV1Nearest: sp.Matrix
    # Next-neighbours pairing
    self.c3Next: sp.Matrix
    self.sV1Next: sp.Matrix

    # Orbital submodule
    self.c3Orb: sp.Matrix
    self.sV1Orb: sp.Matrix
    # Spin submodule
    self.c3Spin: sp.Matrix
    self.sV1Spin: sp.Matrix

    # Basis pairing matrices
    # Orbital submodule
    # Intraorbital pairing
    self.orbYz: sp.Matrix
    self.orbZx: sp.Matrix
    self.orbXy: sp.Matrix
    # Even interorbital pairing
    self.orbEvenYzZx: sp.Matrix
    self.orbEvenYzXy: sp.Matrix
    self.orbEvenZxXy: sp.Matrix
    # Odd interorbital pairing
    self.orbOddYzZx: sp.Matrix
    self.orbOddYzXy: sp.Matrix
    self.orbOddZxXy: sp.Matrix
    self.orbBasis: list[sp.Matrix]

    # Sublattice submodule
    # TODO: think about the construction that will take into account multi-lattice (>2) setups
    self.interLat: sp.Matrix
    self.intraLat: sp.Matrix
    self.interLatBasis: sp.Matrix
    self.intraLatBasis: sp.Matrix

    # Spin submodule
    # Pauli matrices
    self.s0: sp.Matrix
    self.sx: sp.Matrix
    self.sy: sp.Matrix
    self.sz: sp.Matrix
    self.spinBasis: list[sp.Matrix]

    self.kx, self.ky = sp.symbols("kx ky", real=True)
    self.k1 = self.ky
    self.k2 = sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky
    self.k3 = -sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky

    self.kReciprocalBasis1, self.kReciprocalBasis2 = sp.symbols("k^basis_1 k^basis_2", real=True)

    self.k1Next = sp.sqrt(3) * self.kx
    self.k2Next = sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky
    self.k3Next = -sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky

    self.__createGenerators()
    self.__createBasisPairingMatrices()

    logger.info(f"Initialized SymmetryResolver class with nSublats = {self.nSublats}")

  def __createGenerators(self):
    """
    Initializes generators of symmetry in all submodules.
    """
    # Real-space submodule
    # On-site pairing
    self.c3Onsite = sp.Matrix([[1]])
    self.sV1Onsite = sp.Matrix([[1]])
    # Nearest-neighbours pairing
    self.c3Nearest = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    self.sV1Nearest = sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
    # Next-neighbors pairing
    self.c3Next = sp.Matrix([
      [0, 0, 1, 0, 0, 0],
      [0, 0, 0, 1, 0, 0],
      [0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 1],
      [1, 0, 0, 0, 0, 0],
      [0, 1, 0, 0, 0, 0],
    ])
    self.sV1Next = sp.Matrix([
      [0, 0, 0, 1, 0, 0],
      [0, 0, 1, 0, 0, 0],
      [0, 1, 0, 0, 0, 0],
      [1, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 1],
      [0, 0, 0, 0, 1, 0],
    ])

    # Orbital submodule
    self.c3Orb = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    self.sV1Orb = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    # Spin submodule
    self.c3Spin = sp.Matrix([
      [1, 0, 0, 0],
      [0, sp.cos(sp.pi * 2 / 3), sp.sin(sp.pi * 2 / 3), 0],
      [0, -sp.sin(sp.pi * 2 / 3), sp.cos(sp.pi * 2 / 3), 0],
      [0, 0, 0, 1],
    ])
    self.sV1Spin = sp.Matrix([
      [1, 0, 0, 0],
      [0, sp.Rational(1, 2), sp.sqrt(3) / sp.S(2), 0],
      [0, sp.sqrt(3) / sp.S(2), -sp.Rational(1, 2), 0],
      [0, 0, 0, 1],
    ])

  def __createBasisPairingMatrices(self):
    """
    Construct basis of pairing matrices for each submodule.
    """
    # Define matrices that represent intraorbital coupling for a given index
    # in the irreducible representation eigenvector.
    # Intraorbital coupling
    self.orbYz = sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]])
    self.orbZx = sp.Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]])
    self.orbXy = sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]])

    # Interorbital-even coupling
    self.orbEvenYzZx = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    self.orbEvenYzXy = sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]])
    self.orbEvenZxXy = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])

    # Interorbital-odd coupling
    self.orbOddYzZx = sp.Matrix([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
    self.orbOddYzXy = sp.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
    self.orbOddZxXy = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, -1, 0]])
    # self.orbBasis = [
    #   self.orbYz,
    #   self.orbZx,
    #   self.orbXy,
    #   self.orbEvenYzXy,
    #   self.orbEvenYzXy,
    #   self.orbEvenZxXy,
    #   self.orbOddYzXy,
    #   self.orbOddYzXy,
    #   self.orbOddZxXy,
    # ]
    self.orbBasis = [
      sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]]),
      sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]]),
      sp.Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]]),
      sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]]),
      sp.Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]]),
      sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]]),
      sp.Matrix([[0, 0, 0], [0, 0, 0], [1, 0, 0]]),
      sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 1, 0]]),
      sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]]),
    ]
    self.interLat = sp.zeros(self.nSublats)
    for i in range(self.nSublats - 1):
      self.interLat[i, i + 1] = 1  # Right stripe (upper diagonal)
      self.interLat[i + 1, i] = 1  # Left stripe (lower diagonal)

    self.intraLat = sp.eye(self.nSublats)

    self.interLatBasis = sp.Matrix([sp.exp(sp.I * self.k3), sp.exp(sp.I * self.k2), sp.exp(sp.I * self.k1)])
    self.intraLatBasis = sp.Matrix([
      1,
      sp.exp(sp.I * self.k1Next),
      sp.exp(sp.I * self.k2Next),
      sp.exp(sp.I * self.k3Next),
      sp.exp(sp.I * (-self.k1Next)),
      sp.exp(sp.I * (-self.k2Next)),
      sp.exp(sp.I * (-self.k3Next)),
    ])

    # Pauli matrices
    self.s0 = sp.eye(2)
    self.sx = sp.Matrix([[0, 1], [1, 0]])
    self.sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    self.sz = sp.Matrix([[1, 0], [0, -1]])
    self.spinBasis = [self.s0, self.sx, self.sy, self.sz]

  def getOrbChannelToCanonicalTransformation(self) -> sp.Matrix:
    """
    Get transformation between canonical ordering of orbital pairing matrix
    and channel-resolved ordering. In the latter, the basis matrices for orbital pairing are
    intraorbital, even interorbital and odd interorbital.
    """
    # Create 9x9 matrix, where each column corresponds to vectorized 3x3 basis matrix M
    nOrbElems = self.orbYz.shape[0] * self.orbYz.shape[1]
    B = sp.Matrix.hstack(*[M.reshape(nOrbElems, 1) for M in self.orbBasis])
    return B

  def getProjectionsEigenvectors(self) -> dict[str, list[tuple[int, int, list[sp.Matrix]]]]:
    """
    Solve eigenproblem for projection operators and return set of eigenvectors corresponding
    to eigenvalues 1 (projected states) for each irreducible representation.
    """
    # We have to take into consideration all possible hoppings
    c3NeighborsTotal = sp.Matrix.diag(self.c3Onsite, self.c3Nearest, self.c3Next)
    sV1NeighborsTotal = sp.Matrix.diag(self.sV1Onsite, self.sV1Nearest, self.sV1Next)

    # Take tensor product of orbital representations to account for
    # intra- and interorbital pairing.
    # Apply basis change B, since we want to move from canonical ordering (d_11, d_12, d_13, d_21, ..., d_33)
    # To a new basis of pairing channels, namely:
    # 1) intraorbital
    # 2) even interorbital
    # 3) odd interorbital
    # B = self.getOrbChannelToCanonicalTransformation()
    # c3OrbTotal = B.inv() * TensorProduct(self.c3Orb, self.c3Orb) * B
    # sV1OrbTotal = B.inv() * TensorProduct(self.sV1Orb, self.sV1Orb) * B
    c3OrbTotal = TensorProduct(self.c3Orb, self.c3Orb)
    sV1OrbTotal = TensorProduct(self.sV1Orb, self.sV1Orb)

    c3Total = TensorProduct(self.c3Spin, c3OrbTotal, c3NeighborsTotal)
    sV1Total = TensorProduct(self.sV1Spin, sV1OrbTotal, sV1NeighborsTotal)

    c3vGroup = C3vGenerator(c3Total, sV1Total)

    symmetryResolver = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )
    projectionMatrices = symmetryResolver.getProjectionOperators(c3vGroup.getOperationsDict())
    multiplicities = symmetryResolver.getMultiplicities(c3vGroup.getOperationsDict())
    for irrep in multiplicities:
      logger.info(f"N({irrep}) = {multiplicities[irrep]}")
    eigenproblem = symmetryResolver.getDiagonalizedProjections(projectionMatrices)
    eigenproblem = symmetryResolver.filterOutProjections(eigenproblem)
    return eigenproblem

  def getSpinAndOrbitalIndicesFromVectorizedMatrix(self, index) -> tuple[int, int]:
    """
    Get spin and orbital indices of a given vectorized matrix.
    The assumption is that the matrix has already be reshaped so that each element of a vector
    contains a vector with neighbors pairing and the only indices left are spin and orbital.

    Parameters:
    index: int
        Index in spin-orbital vectorized matrix

    Returns:
    spinIndex, orbIndex: int, int
        Index of spin and orbital basis matrix
    """
    nOrbBasisMatrices = len(self.orbBasis)

    spin = index // nOrbBasisMatrices
    orb = index % nOrbBasisMatrices

    return spin, orb

  def matricizeIrrepEigenvector(self, eigenvector: sp.Matrix) -> sp.Matrix:
    nOrbBasisMatrices = len(self.orbBasis)
    nSpinBasisMatrices = len(self.spinBasis)
    nNearestNeighborsPerSite = 3
    nNextNeighborsPerSite = 6
    eigenvectorSpinOrbital = eigenvector.reshape(
      nOrbBasisMatrices * nSpinBasisMatrices, nNearestNeighborsPerSite + nNextNeighborsPerSite + 1
    )  # +1 due to onsite pairing

    # nSpin * nOrbitals * nSublattices is the dimension of pairing matrix
    irrepMatrixK = sp.zeros(2 * 3 * self.nSublats, 2 * 3 * self.nSublats)

    for i in range(len(eigenvectorSpinOrbital[:, 0])):
      spin, orb = self.getSpinAndOrbitalIndicesFromVectorizedMatrix(i)
      # Nearest-neighbours pairing
      interLatNeighbors = eigenvectorSpinOrbital[i, 1 : (1 + nNearestNeighborsPerSite)]
      # On-site pairing + next-neighbours pairing
      intraLatNeighbors = sp.Matrix([
        eigenvectorSpinOrbital[i, 0],
        *eigenvectorSpinOrbital[i, (1 + nNearestNeighborsPerSite) :],
      ])

      # TODO: As we are in the real space again, it does not seem necessary to multiply by e^{ikr} factors
      kElemInterLat = interLatNeighbors.dot(self.interLatBasis)
      kElemIntraLat = intraLatNeighbors.dot(self.intraLatBasis)

      elemMatrixInterLat = TensorProduct(-sp.I * self.spinBasis[spin] * self.sy, self.interLat, self.orbBasis[orb])
      elemMatrixIntraLat = TensorProduct(-sp.I * self.spinBasis[spin] * self.sy, self.intraLat, self.orbBasis[orb])

      elemMatrixInterLat *= kElemInterLat
      elemMatrixIntraLat *= kElemIntraLat

      irrepMatrixK += elemMatrixInterLat
      irrepMatrixK += elemMatrixIntraLat

    # Impose fermionic antisymmetry on sublattice hoppings
    irrepMatrixMinusKTransposed = (irrepMatrixK.subs([(self.kx, -self.kx), (self.ky, -self.ky)])).T

    irrepMatrixAntisymmetrized = sp.Rational(1, 2) * (irrepMatrixK - irrepMatrixMinusKTransposed)

    if not self.__fermionicAntisymmetryCheck(irrepMatrixAntisymmetrized):
      logger.error("Fermionic antisymmetry violated")

    return irrepMatrixAntisymmetrized

  def transformDataframeToSympyMatrix(self, rawDataframe: pd.DataFrame) -> sp.Matrix:
    # TODO: Those variables have to be class properties, configurable at input
    nOrbs = 3
    nSpins = 2
    nSublats = 3
    totalDim = nSpins * nSublats * nOrbs
    nNearestNeighborsPerUnitCell = 6
    nNearestNeighborsPerSite = 3
    nNextNeighbors = 6

    pairingMatrix = sp.zeros(totalDim, totalDim)
    for nSubband in rawDataframe["band"].unique():
      for i in rawDataframe["i_band"].unique():
        for j in rawDataframe["j_band"].unique():
          _, iSublatIndex, _ = self.__getDegreesOfFreedomFromIndex(i)
          _, jSublatIndex, _ = self.__getDegreesOfFreedomFromIndex(j)

          currentMatrixElementDataframe = rawDataframe.loc[
            (rawDataframe["band"] == nSubband) & (rawDataframe["i_band"] == i) & (rawDataframe["j_band"] == j)
          ]
          neighborsRe = np.asarray(currentMatrixElementDataframe["gammaRe"])
          neighborsIm = np.asarray(currentMatrixElementDataframe["gammaIm"])
          neighborsCmplx = neighborsRe + 1j * neighborsIm

          scalarKElem = None

          if iSublatIndex == jSublatIndex:  # Intra-lattice pairing
            hoppings = [neighborsCmplx[0]]
            hoppings.extend(neighborsCmplx[1 + nNearestNeighborsPerUnitCell :])
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.intraLatBasis)
          elif iSublatIndex > jSublatIndex:
            hoppings = [neighborsCmplx[1 : nNearestNeighborsPerSite + 1]]
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.interLatBasis)
          elif iSublatIndex < jSublatIndex:
            hoppings = [neighborsCmplx[nNearestNeighborsPerSite + 1 : nNearestNeighborsPerUnitCell + 1]]
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.interLatBasis)

          pairingMatrix[i - 1, j - 1] = scalarKElem

    return pairingMatrix

  def vectorizePairingMatrixReciprocalSpace(self, matrixKSpace: sp.Matrix) -> sp.Matrix:
    shape = sp.shape(matrixKSpace)
    vecDim = shape[0] * shape[1]  # Assuming matrix is 2D
    # zeroList = [0] * vecDim
    vecKSpace = sp.zeros(vecDim, cols=1)
    for i in range(shape[0]):
      for j in range(shape[1]):
        vecIndex = i * shape[1] + j
        vecKSpace[vecIndex] = matrixKSpace[i, j]
    return vecKSpace

  def calculateProjectionFromVectors(self, basisFuncVector: sp.Matrix, vectorToProject: sp.Matrix) -> np.complex128:
    subsForSquareIntegration = {
      self.kx: 2.0 * sp.pi / (sp.sqrt(3.0)) * self.kReciprocalBasis1,
      self.ky: -2.0 * sp.pi / 3.0 * self.kReciprocalBasis1 + 4.0 * sp.pi / 3.0 * self.kReciprocalBasis2,
    }
    projection = basisFuncVector.dot(vectorToProject)
    maxAmplitude = abs(complex(projection.subs({self.kx: 0, self.ky: 0})))
    if maxAmplitude < 1e-6:
      logger.info(f"Discarding projection with max amplitude: {maxAmplitude}")
      return np.complex128(0.0)

    projection = sp.simplify(projection)
    projection = projection.subs(subsForSquareIntegration)

    projection_func = sp.lambdify(
      (self.kReciprocalBasis1, self.kReciprocalBasis2), projection, modules="numpy", cse=True
    )
    # Integrate Re and Im parts separately (dblquad needs real-valued functions)
    resultRe, errRe = integrate.dblquad(
      lambda k1_, k2_: np.real(projection_func(k1_, k2_)),
      -0.5,
      0.5,  # kx limits
      -0.5,
      0.5,  # ky limits
    )
    resultIm, errIm = integrate.dblquad(lambda k1_, k2_: np.imag(projection_func(k1_, k2_)), -0.5, 0.5, -0.5, 0.5)

    result = resultRe + 1j * resultIm
    logger.debug(result)
    logger.debug(f"Error Re: {errRe}, Im: {errIm}")
    return result

  def __getDegreesOfFreedomFromIndex(self, index: int) -> tuple[int, int, int]:
    # TODO: Those variables have to be class properties, configurable at input
    nOrbs = 3
    nSpins = 2
    nSublats = 3
    orbIndex = (index - 1) % nOrbs
    sublatIndex = ((index - 1) // nOrbs) % nSublats
    spinIndex = ((index - 1) // (nOrbs * nSublats)) % nSpins

    return orbIndex, sublatIndex, spinIndex

  def __fermionicAntisymmetryCheck(self, deltaK: sp.Matrix) -> bool:
    deltaMinusKTransposed = (deltaK.subs([(self.kx, -self.kx), (self.ky, -self.ky)])).T
    difference = sp.simplify(deltaK + deltaMinusKTransposed)
    return sp.zeros(*sp.shape(difference)) == difference
