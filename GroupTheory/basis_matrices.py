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
from collections.abc import Sequence
from enum import Enum, auto
from typing import NamedTuple

import sympy as sp
from sympy.physics.quantum import TensorProduct

from Lattice.neighbours_generator import NeighboursGenerator, Shell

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
  """
  Named coordination shells. The value of each member is the shell number used by getNeighborsBasis.
  """

  ONSITE = 0
  NEAREST = 1
  NEXT = 2


class SublatticePairing(Enum):
  INTER = auto()
  INTRA = auto()


# Pauli matrices as module constants
s0: sp.Matrix = sp.eye(2)
sx: sp.Matrix = sp.Matrix([[0, 1], [1, 0]])
sy: sp.Matrix = sp.Matrix([[0, -sp.I], [sp.I, 0]])
sz: sp.Matrix = sp.Matrix([[1, 0], [0, -1]])

# Symbolic 2D operations acting on pairing vectors (x || [-1 1 0], y || [-1 -1 2]).
# The C3 rotation is CLOCKWISE: permutation matrices are built such that P[i, j] = 1 <=> R_cw(C3) delta_j = delta_i,
# which is equivalent to R_ccw(C3) delta_i = delta_j, the convention used by the hand-written NeighborMode matrices.
c3RotationClockwise2D: sp.Matrix = sp.Matrix([
  [sp.cos(-2 * sp.pi / 3), -sp.sin(-2 * sp.pi / 3)],
  [sp.sin(-2 * sp.pi / 3), sp.cos(-2 * sp.pi / 3)],
])
sV1Reflection2D: sp.Matrix = sp.Matrix([
  [-1, 0],
  [0, 1],
])
inversion2D: sp.Matrix = -sp.eye(2)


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
      BasisMatricesFactory.normalizeMatrixBasis(basisMatrices)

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
      BasisMatricesFactory.normalizeMatrixBasis(basisMatrices)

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
  def getNeighborsBasis(mode: NeighborMode | int) -> Representations:
    """
    Generates representations of C3, sigma_v1 and particle exchange acting on the pairing vectors of a given shell.

    For an intralattice shell, particle exchange maps delta -> -delta.
    For an interlattice shell, the vectors are the "forward" ones and particle exchange is identity,
    as it is accounted for by the transposition of sublattices (Delta_{ab}(delta) <-> Delta_{ba}(-delta)).

    Parameters:
    mode: NeighborMode | int
      Number of the coordination shell (0: onsite, 1: nearest, 2: next-nearest, ...)
      or a NeighborMode, whose value is the shell number.
    """
    shellIndex = mode.value if isinstance(mode, NeighborMode) else mode
    shell: Shell = NeighboursGenerator().getShell(shellIndex)
    nVectors = len(shell.vectors)

    logger.info(
      f"Shell r={shell.index}: |r|^2 = {shell.radiusSquared}, {nVectors} pairing vectors, "
      f"{'intralayer (intra-sublattice)' if shell.isIntralattice else 'interlayer (inter-sublattice)'} coupling."
    )

    c3Representation = BasisMatricesFactory.getPermutationRepresentation(shell.vectors, c3RotationClockwise2D)
    sV1Representation = BasisMatricesFactory.getPermutationRepresentation(shell.vectors, sV1Reflection2D)
    if shell.isIntralattice:
      exchangeRepresentation = BasisMatricesFactory.getPermutationRepresentation(shell.vectors, inversion2D)
    else:
      exchangeRepresentation = sp.eye(nVectors)

    basisMatrices = [sp.Matrix([[1]]) for _ in range(nVectors)]
    basisLabels = [f"\\vec{{\\delta}}^{{({i + 1})}}_{{r={shell.index}}}" for i in range(nVectors)]

    return Representations(c3Representation, sV1Representation, exchangeRepresentation, basisMatrices, basisLabels)

  @staticmethod
  def getPermutationRepresentation(vectors: tuple[sp.Matrix, ...] | list[sp.Matrix], operation: sp.Matrix) -> sp.Matrix:
    """
    Constructs a permutation matrix P representing a 2D operation R on a set of vectors, such that
    P[i, j] = 1 <=> R delta_j = delta_i.

    Parameters:
    vectors: Sequence of 2D sympy vectors closed under the operation.
    operation: 2x2 sympy matrix of the operation (for C3 the CLOCKWISE rotation, see c3RotationClockwise2D).

    Returns:
    permutationMatrix: sp.Matrix
    """
    nVectors = len(vectors)
    permutationMatrix: sp.Matrix = sp.zeros(nVectors)
    for j, vector in enumerate(vectors):
      transformed = operation * vector
      matches = [
        i for i, candidate in enumerate(vectors) if (transformed - candidate).applyfunc(sp.simplify).is_zero_matrix
      ]
      if len(matches) != 1:
        raise ValueError(
          f"Transformed vector {list(transformed)} matches {len(matches)} vectors of the set, expected exactly one."
        )
      permutationMatrix[matches[0], j] = 1
    return permutationMatrix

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
    shells: Sequence[NeighborMode | int],
  ) -> tuple[Representations, tuple[int, ...], tuple[int, ...]]:
    """
    Combines the sublattice degree of freedom with pairing vectors of the requested coordination shells.

    Every shell is coupled to the intra-sublattice part of the sublattice basis (sublattice pairs with
    (beta - alpha) mod 3 = 0) if it is an intralattice shell, or to the inter-sublattice part otherwise.
    Shells are invariant subspaces of C3v and particle exchange, therefore the resulting representations
    are block-diagonal, one block per shell, in the order given.

    Parameters:
    sublatBasis: Representations
      Sublattice basis, see BasisMatricesFactory.getSublatticeBasis.
    shells: Sequence[NeighborMode | int]
      Coordination shells to include (0: onsite, 1: nearest, 2: next-nearest, ...).

    Returns:
    realSpaceBasis: Representations
      Combined sublattice and pairing-vector representations.
    nNeighbors: tuple[int, ...]
      Number of pairing vectors of every included shell.
    nSublatBasisMatrices: tuple[int, ...]
      Number of sublattice basis matrices coupled to every included shell.
    """
    shellIndices = [shell.value if isinstance(shell, NeighborMode) else shell for shell in shells]
    if len(shellIndices) == 0:
      raise ValueError("At least one shell has to be requested.")
    if len(set(shellIndices)) != len(shellIndices):
      raise ValueError(f"Shells must not repeat, got {shellIndices}.")

    intraSublatBasis, interSublatBasis = RealSpaceAssembler.splitInterIntraBasis(sublatBasis)

    combinedBasisList: list[Representations] = []
    nNeighbors: list[int] = []
    nSublatBasisMatrices: list[int] = []

    for shellIndex in shellIndices:
      isIntralattice = NeighboursGenerator().getShell(shellIndex).isIntralattice
      subBasis = intraSublatBasis if isIntralattice else interSublatBasis
      if len(subBasis.basisMatrices) == 0:
        logger.warning(
          f"Shell r={shellIndex} is skipped: the sublattice basis has no "
          f"{'intra' if isIntralattice else 'inter'}-sublattice basis matrices to couple it to."
        )
        continue

      neighborsBasis = BasisMatricesFactory.getNeighborsBasis(shellIndex)
      nVectors = len(neighborsBasis.basisMatrices)

      combinedBasisList.append(
        Representations(
          TensorProduct(subBasis.c3, neighborsBasis.c3),
          TensorProduct(subBasis.sV1, neighborsBasis.sV1),
          TensorProduct(subBasis.exchange, neighborsBasis.exchange),
          RealSpaceAssembler.getNeighborExtendedBasisMatrixList(subBasis.basisMatrices, nVectors),
          RealSpaceAssembler.getNeighborExtendedBasisLabelsList(subBasis.basisLabels, neighborsBasis.basisLabels),
        )
      )
      nNeighbors.append(nVectors)
      nSublatBasisMatrices.append(len(subBasis.basisMatrices))

    if len(combinedBasisList) == 0:
      raise ValueError(f"None of the requested shells {shellIndices} couples to the given sublattice basis.")

    realSpaceBasis = Representations(
      sp.Matrix.diag(*[basis.c3 for basis in combinedBasisList]),
      sp.Matrix.diag(*[basis.sV1 for basis in combinedBasisList]),
      sp.Matrix.diag(*[basis.exchange for basis in combinedBasisList]),
      [matrix for basis in combinedBasisList for matrix in basis.basisMatrices],
      [label for basis in combinedBasisList for label in basis.basisLabels],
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
        interBasis.basisLabels.pop(updatedIdx)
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
        intraBasis.basisLabels.pop(updatedIdx)
        nRemovedIntra += 1
      else:
        raise Exception(f"Unknown lattice qualifier: {qualifier}")

    return intraBasis, interBasis

  @staticmethod
  def getInterIntraQualifier(basisMatrix: sp.Matrix) -> SublatticePairing:
    """
    Returns a qualifier whether this basis matrix is intra-sublattice or inter-sublattice.
    Sublattices alpha and beta are geometrically equivalent (same pairing vectors) if (beta - alpha) mod 3 = 0,
    consistently with COMPUTE_SC in hamiltonians.f90. Hence e.g. for more than three sublattices,
    pairing between sublattices 1 and 4 is intra-sublattice.

    Parameters:
    basisMatrix: sp.Matrix
      Sublattice basis matrix

    Returns:
    sublatticePairing: SublatticePairing
      Either INTRA or INTER qualifier.

    Raises:
    ValueError if the matrix mixes intra- and inter-sublattice elements (e.g. SYMMETRIC_SIMPLIFIED
    sublattice basis with more than three sublattices) or is zero.
    """
    nRows, nCols = sp.shape(basisMatrix)
    qualifiers = {
      SublatticePairing.INTRA if (j - i) % 3 == 0 else SublatticePairing.INTER
      for i in range(nRows)
      for j in range(nCols)
      if not sp.Eq(basisMatrix[i, j], 0)
    }
    if len(qualifiers) != 1:
      raise ValueError(
        "Sublattice basis matrix has to be either purely intra-sublattice ((beta - alpha) mod 3 = 0) "
        f"or purely inter-sublattice, but contains elements of {sorted(q.name for q in qualifiers) or 'none'}:\n"
        f"{basisMatrix}"
      )
    return qualifiers.pop()
