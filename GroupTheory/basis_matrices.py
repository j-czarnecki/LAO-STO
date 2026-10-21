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

import copy
import logging
from enum import Enum, auto
from typing import NamedTuple

import sympy as sp
from sympy.physics.quantum import TensorProduct

try:
  from IPython.display import display
except ImportError:
  display = print

logger = logging.getLogger(__name__)


# This tuple defines a standardized output for all getter functions
class Representations(NamedTuple):
  c3: sp.Matrix
  sV1: sp.Matrix
  exchange: sp.Matrix
  basisMatrices: list[sp.Matrix]
  basisLabels: list[str]


class SpinMode(Enum):
  SINGLET = auto()
  TRIPLET = auto()
  BOTH = auto()


class OrbitalMode(Enum):
  """
  DEFAULT: canonical basis for orbitals

  SYMMETRIC: Basis matrices consider intra-orbital (for each orbital)
                  and different even and odd inter-orbital couplings.
                  This mode does put e.g. yz-zx and zx-xy couplings to different basis matrices.

  INTRA: Intraorbital pairing only. Acts on three distinct orbitals d_{yz}, d_{zx}, d_{xy}.
  """

  DEFAULT = auto()
  SYMMETRIC = auto()
  INTRA = auto()


class SublatticeMode(Enum):
  """
  DEFAULT: canonical basis for sublattices

  See OrbitalMode for descriptions. The same applies to sublattices.
  """

  DEFAULT = auto()
  SYMMETRIC_SIMPLIFIED = auto()
  SYMMETRIC_EXTENDED = auto()
  SYMMETRIC_FULL = auto()


class NeighborMode(Enum):
  ONSITE = auto()
  NEAREST = auto()
  NEXT = auto()


class SublatticePairing(Enum):
  INTER = auto()
  INTRA = auto()


# Pauli matrices as module constants
s0: sp.Matrix = sp.eye(2)
sx: sp.Matrix = sp.Matrix([[0, 1], [1, 0]])
sy: sp.Matrix = sp.Matrix([[0, -sp.I], [sp.I, 0]])
sz: sp.Matrix = sp.Matrix([[1, 0], [0, -1]])

nOnsiteNeighborsPerSite = 1
nNearestNeighborsPerSite = 3
nNextNeighborsPerSite = 6


class BasisMatricesFactory:
  @staticmethod
  def getSpinBasis(mode: SpinMode) -> Representations:
    c3Representation: sp.Matrix
    sV1Representation: sp.Matrix
    exchangeRepresentation: sp.Matrix
    basisMatrices: list[sp.Matrix]
    basisLabels: list[str]

    if mode == SpinMode.SINGLET:
      c3Representation = sp.Matrix([[1]])
      sV1Representation = sp.Matrix([[1]])
      exchangeRepresentation = sp.Matrix([[-1]])
      basisMatrices = [-sp.I * s0 * sy]
      basisLabels = ["\\sigma_0"]

    elif mode == SpinMode.TRIPLET:
      c3Representation = sp.Matrix([
        [sp.cos(sp.pi * 2 / 3), sp.sin(sp.pi * 2 / 3), 0],
        [-sp.sin(sp.pi * 2 / 3), sp.cos(sp.pi * 2 / 3), 0],
        [0, 0, 1],
      ])
      sV1Representation = sp.Matrix([
        [1, 0, 0],
        [0, -1, 0],
        [0, 0, -1],
      ])
      exchangeRepresentation = sp.eye(3)
      basisMatrices = [-sp.I * sx * sy, -sp.I * sy * sy, -sp.I * sz * sy]
      basisLabels = ["\\sigma_x", "\\sigma_y", "\\sigma_z"]

    elif mode == SpinMode.BOTH:
      singlet = BasisMatricesFactory.getSpinBasis(SpinMode.SINGLET)
      triplet = BasisMatricesFactory.getSpinBasis(SpinMode.TRIPLET)

      c3Representation = sp.Matrix.diag(singlet.c3, triplet.c3)
      sV1Representation = sp.Matrix.diag(singlet.sV1, triplet.sV1)
      exchangeRepresentation = sp.Matrix.diag(singlet.exchange, triplet.exchange)
      basisMatrices = singlet.basisMatrices + triplet.basisMatrices
      basisLabels = singlet.basisLabels + triplet.basisLabels
    else:
      raise Exception(f"Unknown mode for spin basis: {mode}")

    return Representations(c3Representation, sV1Representation, exchangeRepresentation, basisMatrices, basisLabels)

  @staticmethod
  def getOrbBasis(mode: OrbitalMode) -> Representations:
    nOrbitals = 3

    c3Representation: sp.Matrix
    sV1Representation: sp.Matrix
    exchangeRepresentation: sp.Matrix
    basisMatrices: list[sp.Matrix]
    basisLabels: list[str]

    c3Initial: sp.Matrix = sp.Matrix([
      [0, 1, 0],
      [0, 0, 1],
      [1, 0, 0],
    ])
    sV1Initial: sp.Matrix = sp.Matrix([
      [0, 1, 0],
      [1, 0, 0],
      [0, 0, 1],
    ])
    c3Initial = TensorProduct(c3Initial, c3Initial)
    sV1Initial = TensorProduct(sV1Initial, sV1Initial)

    exchangeInitial: sp.Matrix = BasisMatricesFactory.getTranspositionOperator(nOrbitals)
    basisInitial: list[sp.Matrix] = BasisMatricesFactory.getCanonicalBasis(nOrbitals)

    if mode == OrbitalMode.DEFAULT:
      c3Representation = c3Initial
      sV1Representation = sV1Initial
      exchangeRepresentation = exchangeInitial
      basisMatrices = basisInitial
      basisLabels = [
        "d_{yz}",
        "d_{yz/zx}",
        "d_{yz/xy}",
        "d_{zx/yz}",
        "d_{zx}",
        "d_{zx/xy}",
        "d_{xy/yz}",
        "d_{xy/zx}",
        "d_{xy}",
      ]
    elif mode == OrbitalMode.SYMMETRIC:
      basisMatrices = [
        sp.Matrix([
          [1, 0, 0],
          [0, 0, 0],
          [0, 0, 0],
        ]),  # d_{yz}
        sp.Matrix([
          [0, 0, 0],
          [0, 1, 0],
          [0, 0, 0],
        ]),  # d_{zx}
        sp.Matrix([
          [0, 0, 0],
          [0, 0, 0],
          [0, 0, 1],
        ]),  # d_{xy}
        sp.Matrix([
          [0, 1, 0],
          [1, 0, 0],
          [0, 0, 0],
        ]),  # +d_{yz/zx}
        sp.Matrix([
          [0, 0, 1],
          [0, 0, 0],
          [1, 0, 0],
        ]),  # +d_{yz/xy}
        sp.Matrix([
          [0, 0, 0],
          [0, 0, 1],
          [0, 1, 0],
        ]),  # +d_{zx/xy}
        sp.Matrix([
          [0, 1, 0],
          [-1, 0, 0],
          [0, 0, 0],
        ]),  # -d_{yz/zx}
        sp.Matrix([
          [0, 0, 1],
          [0, 0, 0],
          [-1, 0, 0],
        ]),  # -d_{yz/xy}
        sp.Matrix([
          [0, 0, 0],
          [0, 0, 1],
          [0, -1, 0],
        ]),  # -d_{zx/xy}
      ]

      basisLabels = [
        "d_{yz}",
        "d_{zx}",
        "d_{xy}",
        "d_{yz/zx}^+",
        "d_{yz/xy}^+",
        "d_{zx/xy}^+",
        "d_{yz/zx}^-",
        "d_{yz/xy}^-",
        "d_{zx/xy}^-",
      ]

      BasisMatricesFactory.normalizeMatrixBasis(basisMatrices)

      B: sp.Matrix = BasisMatricesFactory.getNewMatrixBasis(basisMatrices)
      BPseudoInverse: sp.Matrix = B.H

      # Transform all operations to desired basis
      c3Representation = BPseudoInverse * c3Initial * B
      sV1Representation = BPseudoInverse * sV1Initial * B
      exchangeRepresentation = BPseudoInverse * exchangeInitial * B

    elif mode == OrbitalMode.INTRA:
      c3Representation = sp.Matrix([
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 0],
      ])
      sV1Representation: sp.Matrix = sp.Matrix([
        [0, 1, 0],
        [1, 0, 0],
        [0, 0, 1],
      ])
      exchangeRepresentation = sp.Matrix.eye(nOrbitals)
      basisMatrices = [
        sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]]),
      ]
      basisLabels = [
        "d_{yz}",
        "d_{zx}",
        "d_{xy}",
      ]
    else:
      raise Exception(f"Unknown mode for orbital basis: {mode}")

    return Representations(c3Representation, sV1Representation, exchangeRepresentation, basisMatrices, basisLabels)

  @staticmethod
  def getSublatticeBasis(mode: SublatticeMode, nSublattices: int) -> Representations:
    c3Representation: sp.Matrix
    sV1Representation: sp.Matrix
    exchangeRepresentation: sp.Matrix
    basisMatrices: list[sp.Matrix]
    basisLabels: list[str]

    c3Initial: sp.Matrix = sp.Matrix.eye(nSublattices)
    sV1Initial: sp.Matrix = sp.Matrix.eye(nSublattices)
    c3Initial = TensorProduct(c3Initial, c3Initial)
    sV1Initial = TensorProduct(sV1Initial, sV1Initial)
    exchangeInitial: sp.Matrix = BasisMatricesFactory.getTranspositionOperator(nSublattices)
    basisInitial: list[sp.Matrix] = BasisMatricesFactory.getCanonicalBasis(nSublattices)

    if mode == SublatticeMode.DEFAULT:
      c3Representation = c3Initial
      sV1Representation = sV1Initial
      exchangeRepresentation = exchangeInitial
      basisMatrices = basisInitial
      basisLabels = [r"\alpha\alpha" if i % nSublattices else r"\alpha\alpha'" for i in range(nSublattices**2)]
    elif mode == SublatticeMode.SYMMETRIC_SIMPLIFIED:
      basisMatrices = [
        sp.Matrix.eye(nSublattices),  # intra-sublattice
        BasisMatricesFactory.getSymmetricUnities(nSublattices),  # even inter-sublattice
        BasisMatricesFactory.getAntisymmetricUnities(nSublattices),  # odd inter-sublattice
      ]
      basisLabels = ["\\alpha", "\\alpha^+", "\\alpha^-"]
      # Normalizes in-place
      BasisMatricesFactory.normalizeMatrixBasis(basisMatrices)

      B: sp.Matrix = BasisMatricesFactory.getNewMatrixBasis(basisMatrices)
      BPseudoInverse: sp.Matrix = B.H

      # Transform all operations to desired basis
      c3Representation = BPseudoInverse * c3Initial * B
      sV1Representation = BPseudoInverse * sV1Initial * B
      exchangeRepresentation = BPseudoInverse * exchangeInitial * B
    else:
      raise Exception(f"Unknown mode for sublattice basis: {mode}")

    return Representations(c3Representation, sV1Representation, exchangeRepresentation, basisMatrices, basisLabels)

  @staticmethod
  def getNeighborsBasis(mode: NeighborMode) -> Representations:
    c3Representation: sp.Matrix
    sV1Representation: sp.Matrix
    exchangeRepresentation: sp.Matrix
    basisMatrices: list[sp.Matrix]
    basisLabels: list[str]

    if mode == NeighborMode.ONSITE:
      c3Representation = sp.Matrix([[1]])
      sV1Representation = sp.Matrix([[1]])
      exchangeRepresentation = sp.Matrix([[1]])
      basisMatrices = [sp.Matrix([[1]]) for _ in range(nOnsiteNeighborsPerSite)]
      basisLabels = ["\\vec{\\delta}^{(0)}"]
    elif mode == NeighborMode.NEAREST:
      c3Representation = sp.Matrix([
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 0],
      ])
      sV1Representation = sp.Matrix([
        [1, 0, 0],
        [0, 0, 1],
        [0, 1, 0],
      ])
      # Assuming that exhange operation does not take place in nearest neighbors, but swaps the lattices.
      # Therefore exchange of nearest neighbors will be taken into account in the sublattice part.
      # This is an artificial distinction, as sublattices and neighbors should be treated together, as a single submodule
      # accounting for the real space behavior.
      exchangeRepresentation = sp.Matrix.eye(nNearestNeighborsPerSite)
      basisMatrices = [sp.Matrix([[1]]) for _ in range(nNearestNeighborsPerSite)]
      basisLabels = [f"\\vec{{\\delta}}^{ ({i + 1}) }" for i in range(nNearestNeighborsPerSite)]
    elif mode == NeighborMode.NEXT:
      c3Representation = sp.Matrix([
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
      ])
      sV1Representation = sp.Matrix([
        [0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 1, 0],
      ])
      exchangeRepresentation = sp.Matrix([
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
      ])
      basisMatrices = [sp.Matrix([[1]]) for _ in range(nNextNeighborsPerSite)]
      basisLabels = [f"\\vec{{\\delta}}^{ ({i + 1}) }_{{NNN}}" for i in range(nNextNeighborsPerSite)]

    else:
      raise Exception(f"Unknown mode for neighbors basis: {mode}")

    return Representations(c3Representation, sV1Representation, exchangeRepresentation, basisMatrices, basisLabels)

  @staticmethod
  def getTranspositionOperator(nDegreesOfFreedom: int) -> sp.Matrix:
    """
    Constructs a permutation matrix that corresponds to a transposition in a canonical basis.

    Parameters:
    nDegreesOfFreedom: int
      Number of values this degree of freedom can take e.g. for orbitals (d_{yz}, d_{zx}, d_{xy}), nDegreesOfFreedom = 3.
      This corresponds to three orbitals, but spans a space of 3x3 = 9 matrix elements, upon which the transposition operator will act.

    Returns:
    exchangeOperator: sp.Matrix
      Matrix representation of transposition, such that $E(\alpha) = \alpha^T$
    """
    spaceDim = nDegreesOfFreedom * nDegreesOfFreedom
    exchangeOperator: sp.Matrix = sp.Matrix.zeros(spaceDim)
    for i in range(nDegreesOfFreedom):
      for j in range(nDegreesOfFreedom):
        row = i * nDegreesOfFreedom + j  # source: e_ij
        col = j * nDegreesOfFreedom + i  # target: e_ji
        exchangeOperator[row, col] = 1
    return exchangeOperator

  @staticmethod
  def getCanonicalBasis(nDegreesOfFreedom: int) -> list[sp.Matrix]:
    """
    Constructs a canonical basis for a degree of freedom with given number of possible values e.g. for orbitals (d_{yz}, d_{zx}, d_{xy}), nDegreesOfFreedom = 3.

    Parameters:
    nDegreesOfFreedom: int
      Number of values this degree of freedom can take e.g. for orbitals (d_{yz}, d_{zx}, d_{xy}), nDegreesOfFreedom = 3.
      This corresponds to three orbitals, but spans a space of 3x3 = 9 matrix elements.
      As a consequence, canonical basis will be spanned by 9 matrices.

    Returns:
    canonicalBasis: list[sp.Matrix]
      List of basis matrices in canonical basis i.e. matrices that are zero everywhere apart from one element.
      The nonzero element moves along with natural counting along rows.
    """

    spaceDim = nDegreesOfFreedom * nDegreesOfFreedom
    canonicalBasis: list[sp.Matrix] = [sp.Matrix.zeros(nDegreesOfFreedom, nDegreesOfFreedom) for _ in range(spaceDim)]
    for i in range(nDegreesOfFreedom):
      for j in range(nDegreesOfFreedom):
        canonicalIndex = i * nDegreesOfFreedom + j
        canonicalBasis[canonicalIndex][i, j] = 1
    return canonicalBasis

  @staticmethod
  def getSymmetricUnities(dim: int) -> sp.Matrix:
    matrix = sp.Matrix.zeros(dim)
    for i in range(dim):
      for j in range(dim):
        if i != j:
          matrix[i, j] = 1
    return matrix

  @staticmethod
  def getAntisymmetricUnities(dim: int) -> sp.Matrix:
    matrix = sp.Matrix.zeros(dim)
    for i in range(dim):
      for j in range(dim):
        if i != j:
          if j > i:
            matrix[i, j] = 1
          else:
            matrix[i, j] = -1
    return matrix

  @staticmethod
  def getNewMatrixBasis(newBasisMatrices: list[sp.Matrix]) -> sp.Matrix:
    # Assuming square basis matrices
    return sp.Matrix.hstack(*[matrix.reshape(sp.shape(matrix)[0] ** 2, 1) for matrix in newBasisMatrices])

  @staticmethod
  def normalizeMatrixBasis(basisMatrices: list[sp.Matrix]):
    for i in range(len(basisMatrices)):
      basisMatrices[i] = basisMatrices[i] / basisMatrices[i].norm("fro")


class RealSpaceAssembler:
  @staticmethod
  def getRealSpaceBasis(
    sublatBasis: Representations,
    onsiteBasis: Representations | None = None,
    nearestBasis: Representations | None = None,
    nextBasis: Representations | None = None,
  ) -> tuple[Representations, tuple[int, ...], tuple[int, ...]]:
    # Split the exchange operator into intra- and inter-sublattice parts
    intraSublatBasis, interSublatBasis = RealSpaceAssembler.splitInterIntraBasis(sublatBasis)

    combinedBasisList: list[Representations] = []
    nNeighbors: list[int] = []
    nSublatBasisMatrices: list[int] = []

    if onsiteBasis is not None:
      onsiteCombinedBasis = Representations(
        TensorProduct(intraSublatBasis.c3, onsiteBasis.c3),
        TensorProduct(intraSublatBasis.sV1, onsiteBasis.sV1),
        TensorProduct(intraSublatBasis.exchange, onsiteBasis.exchange),
        RealSpaceAssembler.getNeighborExtendedBasisMatrixList(intraSublatBasis.basisMatrices, nOnsiteNeighborsPerSite),
        RealSpaceAssembler.getNeighborExtendedBasisLabelsList(intraSublatBasis.basisLabels, onsiteBasis.basisLabels),
      )
      combinedBasisList.append(onsiteCombinedBasis)
      nNeighbors.append(nOnsiteNeighborsPerSite)
      nSublatBasisMatrices.append(len(intraSublatBasis.basisMatrices))

    if nearestBasis is not None:
      nearestCombinedBasis = Representations(
        TensorProduct(interSublatBasis.c3, nearestBasis.c3),
        TensorProduct(interSublatBasis.sV1, nearestBasis.sV1),
        TensorProduct(interSublatBasis.exchange, nearestBasis.exchange),
        RealSpaceAssembler.getNeighborExtendedBasisMatrixList(interSublatBasis.basisMatrices, nNearestNeighborsPerSite),
        RealSpaceAssembler.getNeighborExtendedBasisLabelsList(interSublatBasis.basisLabels, nearestBasis.basisLabels),
      )
      combinedBasisList.append(nearestCombinedBasis)
      nNeighbors.append(nNearestNeighborsPerSite)
      nSublatBasisMatrices.append(len(interSublatBasis.basisMatrices))

    if nextBasis is not None:
      nextCombinedBasis = Representations(
        TensorProduct(intraSublatBasis.c3, nextBasis.c3),
        TensorProduct(intraSublatBasis.sV1, nextBasis.sV1),
        TensorProduct(intraSublatBasis.exchange, nextBasis.exchange),
        RealSpaceAssembler.getNeighborExtendedBasisMatrixList(intraSublatBasis.basisMatrices, nNextNeighborsPerSite),
        RealSpaceAssembler.getNeighborExtendedBasisLabelsList(intraSublatBasis.basisLabels, nextBasis.basisLabels),
      )
      combinedBasisList.append(nextCombinedBasis)
      nNeighbors.append(nNextNeighborsPerSite)
      nSublatBasisMatrices.append(len(intraSublatBasis.basisMatrices))

    c3Representations: list[sp.Matrix] = []
    sV1Representations: list[sp.Matrix] = []
    exchangeRepresentations: list[sp.Matrix] = []
    basisMatricesRealSpace: list[sp.Matrix] = []
    basisLabelsRealSpace: list[str] = []
    for basis in combinedBasisList:
      c3Representations.append(basis.c3)
      sV1Representations.append(basis.sV1)
      exchangeRepresentations.append(basis.exchange)
      basisMatricesRealSpace += basis.basisMatrices
      basisLabelsRealSpace += basis.basisLabels

    realSpaceBasis = Representations(
      sp.Matrix.diag(*c3Representations),
      sp.Matrix.diag(*sV1Representations),
      sp.Matrix.diag(*exchangeRepresentations),
      basisMatricesRealSpace,
      basisLabelsRealSpace,
    )

    return realSpaceBasis, tuple(nNeighbors), tuple(nSublatBasisMatrices)

  @staticmethod
  def getNeighborExtendedBasisLabelsList(sublatBasisLabels: list[str], neighborBasisLabels: list[str]) -> list[str]:
    labels = []
    for sublatLabel in sublatBasisLabels:
      for neighborLabel in neighborBasisLabels:
        label = sublatLabel + neighborLabel
        labels.append(label)
    return labels

  @staticmethod
  def getNeighborExtendedBasisMatrixList(sublatBasisMatrices: list[sp.Matrix], nNeighbors: int) -> list[sp.Matrix]:
    combinedBasisMatrices = []
    for matrix in sublatBasisMatrices:
      for _ in range(nNeighbors):
        combinedBasisMatrices.append(matrix)
    return combinedBasisMatrices

  @staticmethod
  def splitInterIntraBasis(sublatBasis: Representations) -> tuple[Representations, Representations]:
    # Split the sublattice basis into intra- and inter-sublattice matrices
    intraBasis = copy.deepcopy(sublatBasis)
    interBasis = copy.deepcopy(sublatBasis)

    nRemovedIntra = 0
    nRemovedInter = 0

    for i, matrix in enumerate(sublatBasis.basisMatrices):
      qualifier = RealSpaceAssembler.getInterIntraQualifier(matrix)
      if qualifier == SublatticePairing.INTRA:
        updatedIdx = i - nRemovedInter

        interBasis.c3.row_del(updatedIdx)
        interBasis.c3.col_del(updatedIdx)

        interBasis.sV1.row_del(updatedIdx)
        interBasis.sV1.col_del(updatedIdx)

        interBasis.exchange.row_del(updatedIdx)
        interBasis.exchange.col_del(updatedIdx)

        interBasis.basisMatrices.pop(updatedIdx)
        nRemovedInter += 1
      elif qualifier == SublatticePairing.INTER:
        updatedIdx = i - nRemovedIntra

        intraBasis.c3.row_del(updatedIdx)
        intraBasis.c3.col_del(updatedIdx)

        intraBasis.sV1.row_del(updatedIdx)
        intraBasis.sV1.col_del(updatedIdx)

        intraBasis.exchange.row_del(updatedIdx)
        intraBasis.exchange.col_del(updatedIdx)

        intraBasis.basisMatrices.pop(updatedIdx)
        nRemovedIntra += 1
      else:
        raise Exception(f"Unknown lattice qualifier: {qualifier}")

    return intraBasis, interBasis

  @staticmethod
  def getInterIntraQualifier(basisMatrix: sp.Matrix) -> SublatticePairing:
    """
    Returns a qualifier whether this basis matrix is intra-sublattice or inter-sublattice.
    Needed for proper classification of real space pairing.
    ASSUMPTION: basis function cannot be intra- and inter-sublattice at the same time.

    Parameters:
    basisMatrix: sp.Matrix
      Sublattice basis matrix

    Returns:
    sublatticePairing: SublatticePairing
      Either INTRA or INTER qualifier.
    """

    matrixDim = sp.shape(basisMatrix)[0]
    for i in range(matrixDim):
      if not sp.Eq(basisMatrix[i, i], 0):
        return SublatticePairing.INTRA
    return SublatticePairing.INTER
