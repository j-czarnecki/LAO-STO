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
from scipy import integrate
from tqdm import tqdm

try:
  from IPython.display import display
except ImportError:
  display = print


# caution: path[0] is reserved for script path (or '' in REPL)
from sympy.physics.quantum import TensorProduct

import GroupTheory.operator_properties as operator_properties
from GroupTheory.group_generators import C3vGenerator
from GroupTheory.particle_exchange import ParticleExchangeOperatorClass
from GroupTheory.symbolic_symmetry_projector import SymbolicSymmetryProjectorClass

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

    self.kx, self.ky = sp.symbols("k_x k_y", real=True)
    self.k1 = self.ky
    self.k2 = sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky
    self.k3 = -sp.sqrt(3) / sp.S(2) * self.kx - sp.Rational(1, 2) * self.ky

    self.kReciprocalBasis1, self.kReciprocalBasis2 = sp.symbols("k^basis_1 k^basis_2", real=True)

    self.k1Next = sp.sqrt(3) * self.kx
    self.k2Next = sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky
    self.k3Next = -sp.sqrt(3) / sp.S(2) * self.kx + sp.Rational(3, 2) * self.ky

    self.__createGenerators()
    self.__createBasisPairingMatrices()

    # TODO: Consider specifying some of those values at input
    self.nOrbBasisMatrices: int = len(self.orbBasis)
    self.nSpinBasisMatrices: int = len(self.spinBasis)

    self.nOnsiteNeighborsPerSite: int = 1
    self.nOnsiteNeighborsPerUnitCell: int = self.nSublats
    self.nNearestNeighborsPerSite: int = 3
    # Number of inter-lattice couplings assuming that only adjacent sublattices couple i.e.
    # A->B, B->A, B->C, C->A,
    # but not
    # A->C, C->A.
    self.nNearestNeighborsPerUnitCell: int = 2 * (self.nSublats - 1) * self.nNearestNeighborsPerSite
    self.nNextNeighborsPerSite: int = 6
    self.nNextNeighborsPerUnitCell: int = self.nSublats * self.nNextNeighborsPerSite

    self.nNeighborsPerSite: int = (
      self.nOnsiteNeighborsPerSite + self.nNearestNeighborsPerSite + self.nNextNeighborsPerSite
    )
    # The total dimension of the module covering real-space pairings.
    self.nNeighborsPerUnitCell: int = (
      self.nOnsiteNeighborsPerUnitCell + self.nNearestNeighborsPerUnitCell + self.nNextNeighborsPerSite
    )

    self.onsiteIdxs: tuple[int] = (0,)
    self.nearestNeighborsForwardIdxs: tuple[int, ...] = tuple([i for i in range(1, 1 + self.nNearestNeighborsPerSite)])
    self.nearestNeighborsBackwardIdxs: tuple[int, ...] = tuple([
      i for i in range(1 + self.nNearestNeighborsPerSite, 1 + self.nNearestNeighborsPerUnitCell)
    ])
    self.nextNeighborsPerUnitCellIdxs: tuple[int, ...] = tuple([
      i for i in range(1 + self.nNearestNeighborsPerUnitCell, 1 + self.nNeighborsPerUnitCell)
    ])
    self.nextNeighborsPerSiteIdxs: tuple[int, ...] = tuple([
      i for i in range(1 + self.nNearestNeighborsPerSite, 1 + self.nNeighborsPerUnitCell)
    ])

    self.nSpins: int = 2
    self.nOrbitals: int = 3

    self.__createParticleExchangeRepresentations()

    # To allow index recovery in getSublatAndNeighborIndicesFromVectorizedMatrix()
    lowerOnsite = 0
    upperOnsite = self.nIntraSublatChannels
    self.onsiteIndices = tuple([i for i in range(lowerOnsite, upperOnsite)])
    logger.debug(f"onsiteIndices: {self.onsiteIndices}")

    lowerNearest = upperOnsite
    upperNearest = upperOnsite + self.nInterSublatChannels * self.nNearestNeighborsPerSite
    self.nearestIndices = tuple([i for i in range(lowerNearest, upperNearest)])
    logger.debug(f"nearestIndices: {self.nearestIndices}")

    self.lowerNext = upperNearest
    upperNext = upperNearest + self.nIntraSublatChannels * self.nNextNeighborsPerSite
    self.nextIndices = tuple([i for i in range(lowerNext, upperNext)])
    logger.debug(f"nextIndices: {self.nextIndices}")

    logger.info(f"Initialized SymmetryResolver class with nSublats = {self.nSublats}")

  def __createGenerators(self):
    """
    Initializes generators of symmetry in all submodules.
    """
    # Real-space submodule
    # The $C_{3v}$ point group operations do not mix the sublattices.
    self.c3Sublattice: sp.Matrix = sp.eye(self.nSublats)
    self.sv1Sublattice: sp.Matrix = sp.eye(self.nSublats)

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

    # Orbital submodule defined in canonical basis (acting on [d_yz, d_zx, d_xy] orbitals).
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
    self.orbEvenYzZx = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    self.orbEvenYzXy = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]])
    self.orbEvenZxXy = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])

    # Interorbital-odd coupling
    self.orbOddYzZx = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
    self.orbOddYzXy = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
    self.orbOddZxXy = (sp.S(1) / sp.sqrt(2)) * sp.Matrix([[0, 0, 0], [0, 0, 1], [0, -1, 0]])
    self.orbBasis = [
      self.orbYz,
      self.orbZx,
      self.orbXy,
      self.orbEvenYzZx,
      self.orbEvenYzXy,
      self.orbEvenZxXy,
      self.orbOddYzZx,
      self.orbOddYzXy,
      self.orbOddZxXy,
    ]
    # self.orbBasis = [
    #   sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]]),
    #   sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]]),
    #   sp.Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]]),
    #   sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]]),
    #   sp.Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]]),
    #   sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]]),
    #   sp.Matrix([[0, 0, 0], [0, 0, 0], [1, 0, 0]]),
    #   sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 1, 0]]),
    #   sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]]),
    # ]

    # Define matrices that represent intralattice, odd-interlattice and even-interlattice pairings.
    # Assume that the physically significant pairing channels couple only adjacent sublattices i.e.
    # A->B, B->A, B->C, C->A etc.
    # but not
    # A->C, C->A etc.

    self.sublatBasis = []
    self.intraSublatBasis = []
    self.interSublatBasis = []
    # Classify each intra-lattice and inter-lattice channel as a distinct entity.
    # This will let us distinguish A->B from B->C, A->A from B->B etc.

    # Each intralattice is a different channel
    # for i in range(self.nSublats):
    #   basisMatrix = sp.zeros(self.nSublats)
    #   basisMatrix[i, i] = 1
    #   self.sublatBasis.append(basisMatrix)

    # # Each even-interlattice is a different channel
    # for i in range(self.nSublats - 1):
    #   basisMatrix = sp.zeros(self.nSublats)
    #   basisMatrix[i, i + 1] = sp.S(1) / sp.sqrt(2)  # Right stripe (upper diagonal)
    #   basisMatrix[i + 1, i] = sp.S(1) / sp.sqrt(2)  # Left stripe (lower diagonal)
    #   self.sublatBasis.append(basisMatrix)

    # # Each odd-interlattice is a different channel
    # for i in range(self.nSublats - 1):
    #   basisMatrix = sp.zeros(self.nSublats)
    #   basisMatrix[i, i + 1] = sp.S(1) / sp.sqrt(2)  # Right stripe (upper diagonal)
    #   basisMatrix[i + 1, i] = sp.S(-1) / sp.sqrt(2)  # Left stripe (lower diagonal)
    #   self.sublatBasis.append(basisMatrix)

    # Classify each intra-lattice and inter-lattice channel as a compund entity.
    # This will NOT let us distinguish A->B from B->C, A->A from B->B etc.
    # Instead, we treat intralattice couplings as a single channel altogether,
    # all odd-interlattice pairing as single channel and all even-interlattice as a single channel.
    # Then, we are left with three general pairing channels:
    # intralattice, even-interlattice and odd-interlattice.

    # Intralattice is a single channel
    basisMatrix = sp.eye(self.nSublats)
    self.sublatBasis.append(basisMatrix)
    self.intraSublatBasis.append(basisMatrix)

    # Even-interlattice is a single channel
    basisMatrix = sp.zeros(self.nSublats)
    for i in range(self.nSublats - 1):
      basisMatrix[i, i + 1] = 1  # Right stripe (upper diagonal)
      basisMatrix[i + 1, i] = 1  # Left stripe (lower diagonal)
    self.sublatBasis.append(basisMatrix)
    self.interSublatBasis.append(basisMatrix)

    # Odd-interlattice is a single channel
    basisMatrix = sp.zeros(self.nSublats)
    for i in range(self.nSublats - 1):
      basisMatrix[i, i + 1] = 1  # Right stripe (upper diagonal)
      basisMatrix[i + 1, i] = -1  # Left stripe (lower diagonal)
    self.sublatBasis.append(basisMatrix)
    self.interSublatBasis.append(basisMatrix)

    # Normalize sublat pairing matrices (only for compund channels)
    for i, basisMatrix in enumerate(self.sublatBasis):
      self.sublatBasis[i] = basisMatrix / sp.sqrt(sum(basisMatrix))
    for i, basisMatrix in enumerate(self.intraSublatBasis):
      self.intraSublatBasis[i] = basisMatrix / sp.sqrt(sum(basisMatrix))
    for i, basisMatrix in enumerate(self.interSublatBasis):
      self.interSublatBasis[i] = basisMatrix / sp.sqrt(sum(basisMatrix))

    # K-space basis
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
    # Each Pauli matrix has to take into account the unitary part of the time reversal operator, since
    # the coupling takes place between time-reversed pairs $(k, \sigma)$ and $-k, \overline{\sigma}$.
    self.spinBasis = [
      -sp.I * self.s0 * self.sy,
      -sp.I * self.sx * self.sy,
      -sp.I * self.sy * self.sy,
      -sp.I * self.sz * self.sy,
    ]

  def __createParticleExchangeRepresentations(self):
    self.onsiteExchange = sp.Matrix([[1]])
    self.nearestExchange = sp.eye(self.nNearestNeighborsPerSite)
    self.nextExchange = sp.Matrix([
      [0, 0, 0, 1, 0, 0],
      [0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 1],
      [1, 0, 0, 0, 0, 0],
      [0, 1, 0, 0, 0, 0],
      [0, 0, 1, 0, 0, 0],
    ])

    self.nIntraSublatChannels = len(self.intraSublatBasis)
    self.intraSublatExchange = sp.eye(self.nIntraSublatChannels)

    self.nInterSublatChannels = len(self.interSublatBasis)
    if self.nInterSublatChannels % 2 != 0:
      logger.error(f"Number of inter-sublattice pairing channels should be even, but is {len(self.interSublatBasis)}")
      raise Exception(
        f"Number of inter-sublattice pairing channels should be even, but is {len(self.interSublatBasis)}"
      )
    self.nEvenInterSublatChannels = self.nInterSublatChannels // 2
    self.nOddInterSublatChannels = self.nInterSublatChannels // 2

    self.evenInterSublatExchange = sp.eye(self.nEvenInterSublatChannels)
    self.oddInterSublatExchange = -sp.eye(self.nOddInterSublatChannels)
    self.interSublatExchange = sp.diag(self.evenInterSublatExchange, self.oddInterSublatExchange)

    self.realSpaceExchange = sp.diag(
      TensorProduct(self.intraSublatExchange, self.onsiteExchange),
      TensorProduct(self.interSublatExchange, self.nearestExchange),
      TensorProduct(self.intraSublatExchange, self.nextExchange),
    )

    # Canonical orbital basis
    self.orbExchange = sp.Matrix([
      [1, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 1, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 1, 0, 0],
      [0, 1, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 1, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 1, 0],
      [0, 0, 1, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 1, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 1],
    ])

    # Channel-resolved orbital basis
    # self.intraOrbExchange = sp.eye(self.nOrbitals)
    # self.evenInterOrbExchange = sp.eye(self.nOrbitals)
    # self.oddInterOrbExchange = -sp.eye(self.nOrbitals)
    # self.orbExchange = sp.diag(self.intraOrbExchange, self.evenInterOrbExchange, self.oddInterOrbExchange)

    # Spin basis (already taking into account multiplication by unitary part of time-reversal operator)
    self.spinExchange = sp.Matrix([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])

  def getOrbChannelToCanonicalTransformation(self) -> sp.Matrix:
    """
    Get transformation between canonical ordering of orbital pairing matrix
    and channel-resolved ordering. In the latter, the basis matrices for orbital pairing are
    intraorbital, even interorbital and odd interorbital.
    """
    # Create 9x9 matrix, where each column corresponds to vectorized 3x3 basis matrix M
    nOrbElems = self.orbYz.shape[0] * self.orbYz.shape[1]
    B = sp.Matrix.hstack(*[M.reshape(nOrbElems, 1) for M in self.orbBasis])
    logger.info("B matrix for orbital transformation: ")
    display(B)
    return B

  def getSublatChannelToCanonicalTransformation(self) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    """
    Get transformation between canonical ordering of sublattice pairing matrix
    and channel-resolved ordering. In the latter, the basis matrices for sublattice pairing are
    intralattice, even interlattice and odd interlattice, but the couplings take place only between
    adjacent lattices.
    """
    nSublatElems = self.nSublats**2
    totalB = sp.Matrix.hstack(*[M.reshape(nSublatElems, 1) for M in self.sublatBasis])
    logger.info("B matrix for total sublattice transformation: ")
    display(totalB)

    intralatB = sp.Matrix.hstack(*[M.reshape(nSublatElems, 1) for M in self.intraSublatBasis])
    logger.info("B matrix for intra-sublattice transformation: ")
    display(intralatB)

    interlatB = sp.Matrix.hstack(*[M.reshape(nSublatElems, 1) for M in self.interSublatBasis])
    logger.info("B matrix for inter-sublattice transformation: ")
    display(interlatB)

    return totalB, intralatB, interlatB

  def getProjectionsEigenvectors(
    self,
    onsite: bool = True,
    nearest: bool = True,
    next: bool = True,
    intraOrb: bool = True,
    interOrb: bool = True,
    spin: bool = True,
  ) -> dict[str, list[tuple[int, int, list[sp.Matrix]]]]:
    """
    Solve eigenproblem for projection operators and return set of eigenvectors corresponding
    to eigenvalues 1 (projected states) for each irreducible representation.
    """

    # All lattice pairing channels are left invariant under operations of $C_{3v}$
    c3SublatIntra = sp.eye(len(self.intraSublatBasis))
    sv1SublatIntra = sp.eye(len(self.intraSublatBasis))

    c3SublatInter = sp.eye(len(self.interSublatBasis))
    sv1SublatInter = sp.eye(len(self.interSublatBasis))

    # We have to take into consideration all possible hoppings
    c3Pairings: list[sp.Matrix] = []
    sv1Pairings: list[sp.Matrix] = []

    if onsite:
      c3Pairings.append(sp.Matrix(TensorProduct(c3SublatIntra, self.c3Onsite)))
      sv1Pairings.append(sp.Matrix(TensorProduct(sv1SublatIntra, self.sV1Onsite)))
    if nearest:
      c3Pairings.append(sp.Matrix(TensorProduct(c3SublatInter, self.c3Nearest)))
      sv1Pairings.append(sp.Matrix(TensorProduct(sv1SublatInter, self.sV1Nearest)))
    if next:
      c3Pairings.append(sp.Matrix(TensorProduct(c3SublatIntra, self.c3Next)))
      sv1Pairings.append(sp.Matrix(TensorProduct(sv1SublatIntra, self.sV1Next)))

    c3NeighborsTotal: sp.Matrix
    sV1NeighborsTotal: sp.Matrix
    if onsite or nearest or next:
      c3NeighborsTotal = sp.Matrix.diag(*c3Pairings)
      sV1NeighborsTotal = sp.Matrix.diag(*sv1Pairings)

    # Take tensor product of orbital representations to account for
    # intra- and interorbital pairing.
    # Apply basis change B, since we want to move from canonical ordering (d_11, d_12, d_13, d_21, ..., d_33)
    # To a new basis of pairing channels, namely:
    # 1) intraorbital
    # 2) even interorbital
    # 3) odd interorbital
    # orbB = self.getOrbChannelToCanonicalTransformation()

    # c3OrbTotal = B.inv() * TensorProduct(self.c3Orb, self.c3Orb) * B
    # sV1OrbTotal = B.inv() * TensorProduct(self.sV1Orb, self.sV1Orb) * B

    # latB = self.getSublatChannelToCanonicalTransformation()

    # The following should yield unit matrices. Since operations of $C_{3v}$ point group leave the sublattices invariant
    # so should the channels be left withouth changes.
    # c3SublatTotal = B_lat_inv * TensorProduct(self.c3Sublattice, self.c3Sublattice) * B_lat
    # sv1SublatTotal = B_lat_inv * TensorProduct(self.sv1Sublattice, self.sv1Sublattice) * B_lat

    c3OrbPairings: list[sp.Matrix] = []
    sv1OrbPairings: list[sp.Matrix] = []
    if intraOrb:
      c3OrbPairings.append(self.c3Orb)
      sv1OrbPairings.append(self.sV1Orb)
    if interOrb:
      c3OrbPairings.append(self.c3Orb)
      sv1OrbPairings.append(self.sV1Orb)

    c3OrbTotal: sp.Matrix
    sV1OrbTotal: sp.Matrix
    if intraOrb or interOrb:
      c3OrbTotal = TensorProduct(*c3OrbPairings)
      sV1OrbTotal = TensorProduct(*sv1OrbPairings)

    c3TotalPairings = []
    sv1TotalPairings = []

    if spin:
      c3TotalPairings.append(self.c3Spin)
      sv1TotalPairings.append(self.sV1Spin)
    if intraOrb or interOrb:
      c3TotalPairings.append(c3OrbTotal)
      sv1TotalPairings.append(sV1OrbTotal)
    if onsite or nearest or next:
      c3TotalPairings.append(c3NeighborsTotal)
      sv1TotalPairings.append(sV1NeighborsTotal)

    c3Total = TensorProduct(*c3TotalPairings)
    sV1Total = TensorProduct(*sv1TotalPairings)

    c3vGroup = C3vGenerator(c3Total, sV1Total)

    symmetryResolver = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )
    # Save projection matrices for later use
    self.projectionMatrices = symmetryResolver.getProjectionOperators(c3vGroup.getOperationsDict())
    multiplicities = symmetryResolver.getMultiplicities(c3vGroup.getOperationsDict())
    for irrep in multiplicities:
      logger.info(f"N({irrep}) = {multiplicities[irrep]}")
    eigenproblem = symmetryResolver.getDiagonalizedProjections(self.projectionMatrices)
    eigenproblem = symmetryResolver.filterOutProjections(eigenproblem)
    eigenproblem = symmetryResolver.getOrthonormalizedProjectionsEigenproblemSolutions(eigenproblem)
    return eigenproblem

  def antisymmetrizeProjectionEigenvectors(
    self,
    eigenvecs: dict[str, list[tuple[int, int, list[sp.Matrix]]]],
    onsite: bool = True,
    nearest: bool = True,
    next: bool = True,
    intraOrb: bool = True,
    interOrb: bool = True,
    spin: bool = True,
  ) -> dict[str, list[sp.Matrix]]:
    exchangeOperators: list[sp.Matrix] = []

    # The order is crucial, since it has to stay consistent with the definition of projetor's eigenvectors.
    if spin:
      exchangeOperators.append(self.spinExchange)
    if intraOrb and interOrb:
      exchangeOperators.append(self.orbExchange)
    # Real space exchange
    if onsite and nearest and next:
      exchangeOperators.append(self.realSpaceExchange)

    self.particleExchangeOperator = ParticleExchangeOperatorClass(sp.Matrix(TensorProduct(*exchangeOperators)))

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
        self.particleExchangeOperator.particleExchangeOperatorMatrix, projectorEigvecs
      )

      if not operator_properties.isInvolution(particleSwapOperatorInIrrepBasis):
        display(self.particleExchangeOperator.particleExchangeOperatorMatrix)
        display(particleSwapOperatorInIrrepBasis)
        raise Exception("Particle swap operator lost involution property in new basis")

      particleSwapEigvecs = particleSwapOperatorInIrrepBasis.eigenvects()

      # Pick only the subspace spanned by eigenvectors with $\lambda = -1$ - they obey Fermionic antisymmetry.
      antisymmetricSolutions = self.particleExchangeOperator.getFermionicEigenvectors(particleSwapEigvecs)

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
        originalDim = sp.shape(self.particleExchangeOperator.particleExchangeOperatorMatrix)[0]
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

  def isProjectorProperEigenvector(self, irrep: str, vector: sp.Matrix) -> bool:
    projector = self.projectionMatrices[irrep]
    result = projector * vector
    difference = sp.simplify(vector - result)
    return sp.zeros(*sp.shape(difference)) == difference

  def isExchangeAntisymmetricEigenvector(self, vector: sp.Matrix) -> bool:
    result = self.particleExchangeOperator.particleExchangeOperatorMatrix * vector
    # Particle exchange should yield eigenvalues -1 so that
    # $\Epsilon \vec{v} = - \vec{v}$
    difference = sp.simplify(vector + result)
    return sp.zeros(*sp.shape(difference)) == difference

  def getSpinAndOrbitalIndicesFromVectorizedMatrix(
    self,
    index: int,
  ) -> tuple[int, int]:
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

  def getSublatAndNeighborIndicesFromVectorizedMatrix(
    self,
    index: int,
  ) -> tuple[int, int]:
    # Assuming that intra-sublattice basis matrices are stored first in self.sublatBasis and
    # they are followed by inter-sublattice basis matrices.
    if index in self.onsiteIndices:
      sublat = index // self.nOnsiteNeighborsPerSite
      neigh = index % self.nOnsiteNeighborsPerSite
    elif index in self.nearestIndices:
      shiftedIndex = index - self.nIntraSublatChannels
      sublat = self.nIntraSublatChannels + (shiftedIndex // self.nNearestNeighborsPerSite)
      neigh = self.nIntraSublatChannels + (shiftedIndex % self.nNearestNeighborsPerSite)
    elif index in self.nextIndices:
      shiftedIndex = index - self.lowerNext
      sublat = shiftedIndex // self.nNextNeighborsPerSite
      # The lowerNearest below is introduced by purpose, as the interlattice neighbors take values [1,3],
      # therefore next neigbors should take values [4, 9].
      neigh = self.nIntraSublatChannels + (shiftedIndex % self.nNextNeighborsPerSite)
    else:
      raise Exception("Index is not in any list")

    return sublat, neigh

  def matricizeIrrepEigenvector(self, eigenvector: sp.Matrix) -> list[sp.Matrix]:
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

    totalSpinOrbBasisMatrices = self.nOrbBasisMatrices * self.nSpinBasisMatrices
    totalRealSpaceElems = (
      self.nIntraSublatChannels * (self.nNextNeighborsPerSite + self.nOnsiteNeighborsPerSite)
      + self.nInterSublatChannels * self.nNearestNeighborsPerSite
    )
    totalMatrixDim = self.nSpins * self.nOrbitals * self.nSublats
    eigenvectorSpinOrbital = eigenvector.reshape(totalSpinOrbBasisMatrices, totalRealSpaceElems)

    deltaMatricesList: list[sp.Matrix] = [
      sp.zeros(totalMatrixDim, totalMatrixDim) for _ in range(self.nNeighborsPerSite)
    ]

    for realSpaceIdx in tqdm(range(totalRealSpaceElems)):
      sublat, neigh = self.getSublatAndNeighborIndicesFromVectorizedMatrix(realSpaceIdx)
      # logger.debug(f"realSpaceIdx: {realSpaceIdx}, sublat: {sublat}, neigh: {neigh}")
      for spinOrbIdx in range(totalSpinOrbBasisMatrices):
        spin, orb = self.getSpinAndOrbitalIndicesFromVectorizedMatrix(spinOrbIdx)
        # logger.debug(f"spinOrbIdx: {spinOrbIdx}, spin: {spin}, orb: {orb}")

        elemMatrix = sp.zeros(totalMatrixDim, totalMatrixDim)
        eigenvectorElementValue = eigenvectorSpinOrbital[spinOrbIdx, realSpaceIdx]
        elemMatrix = TensorProduct(self.spinBasis[spin], self.sublatBasis[sublat], self.orbBasis[orb])
        deltaMatricesList[neigh] += elemMatrix * eigenvectorElementValue

    return deltaMatricesList

  def transformDataframeToSympyMatrixRealSpace(self, rawDataframe: pd.DataFrame) -> list[sp.Matrix]:
    totalDim = self.nSpins * self.nSublats * self.nOrbitals

    pairingMatrixList = [sp.zeros(totalDim, totalDim) for _ in range(self.nNeighborsPerSite)]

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

  def transformDataframeToSympyMatrix(self, rawDataframe: pd.DataFrame) -> sp.Matrix:
    totalDim = self.nSpins * self.nSublats * self.nOrbitals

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
            hoppings.extend(neighborsCmplx[1 + self.nNearestNeighborsPerUnitCell :])
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.intraLatBasis)
          elif iSublatIndex > jSublatIndex:
            hoppings = [neighborsCmplx[1 : self.nNearestNeighborsPerSite + 1]]
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.interLatBasis)
          elif iSublatIndex < jSublatIndex:
            hoppings = [neighborsCmplx[self.nNearestNeighborsPerSite + 1 : self.nNearestNeighborsPerUnitCell + 1]]
            hoppingsVector = sp.Matrix(hoppings)
            scalarKElem = hoppingsVector.dot(self.interLatBasis)

          pairingMatrix[i - 1, j - 1] = scalarKElem

    return pairingMatrix

  def vectorizePairingMatrix(self, matrixKSpace: sp.Matrix) -> sp.Matrix:
    shape = sp.shape(matrixKSpace)
    vecDim = shape[0] * shape[1]  # Assuming matrix is 2D
    # zeroList = [0] * vecDim
    vec = sp.zeros(vecDim, cols=1)
    for i in range(shape[0]):
      for j in range(shape[1]):
        vecIndex = i * shape[1] + j
        vec[vecIndex] = matrixKSpace[i, j]
    return vec

  def calculateProjectionFromVectorsReciprocalSpace(
    self, basisFuncVector: sp.Matrix, vectorToProject: sp.Matrix
  ) -> np.complex128:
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

  def calculateProjectionFromVectorsRealSpace(
    self, basisFuncVector: sp.Matrix, vectorToProject: sp.Matrix
  ) -> np.complex128:
    projection = basisFuncVector.dot(vectorToProject)
    return np.complex128(projection)

  def checkOrthonormalityBetweenIrreps(self, eigenvecs: dict[str, list[sp.Matrix]]) -> bool:
    for iIrrep, iEigvecs in eigenvecs.items():
      for jIrrep, jEigvecs in eigenvecs.items():
        if iIrrep != jIrrep:
          for iEigvec in iEigvecs:
            for jEigvec in jEigvecs:
              projection = iEigvec.dot(jEigvec)
              if sp.simplify(projection) != sp.S(0):
                logger.error("Eigenvectors in different IRs are not orthogonal")
                return False
    return True

  def __getDegreesOfFreedomFromIndex(self, index: int) -> tuple[int, int, int]:
    orbIndex = (index - 1) % self.nOrbitals
    sublatIndex = ((index - 1) // self.nOrbitals) % self.nSublats
    spinIndex = ((index - 1) // (self.nOrbitals * self.nSublats)) % self.nSpins

    return orbIndex, sublatIndex, spinIndex

  def __fermionicAntisymmetryCheck(self, deltaK: sp.Matrix) -> bool:
    deltaMinusKTransposed = (deltaK.subs([(self.kx, -self.kx), (self.ky, -self.ky)])).T
    difference = sp.simplify(deltaK + deltaMinusKTransposed)
    return sp.zeros(*sp.shape(difference)) == difference

  def __fermionicAntisymmetryCheckRealSpace(self, deltaPlus: sp.Matrix, deltaMinus: sp.Matrix) -> bool:
    deltaMinusTransposed = deltaMinus.T
    difference = sp.simplify(deltaPlus + deltaMinusTransposed)
    return sp.zeros(*sp.shape(difference)) == difference

  def __isZeroMatrix(self, matrix: sp.Matrix) -> bool:
    return sp.zeros(*sp.shape(matrix)) == matrix

  def __getOppositeNeighborIndex(self, neigh) -> int | None:
    if neigh == 0:
      return 0
    elif neigh <= self.nNearestNeighborsPerUnitCell:
      previousNeighborsLastIndex = 1
      neighIndexShifted = neigh - previousNeighborsLastIndex
      oppositeNeightShifted = (
        neighIndexShifted + (self.nNearestNeighborsPerUnitCell // 2)
      ) % self.nNearestNeighborsPerUnitCell
      return previousNeighborsLastIndex + oppositeNeightShifted
    elif neigh <= self.nNextNeighborsPerSite + self.nNearestNeighborsPerUnitCell:
      previousNeighborsLastIndex = self.nNearestNeighborsPerUnitCell + 1
      neighIndexShifted = neigh - previousNeighborsLastIndex
      oppositeNeightShifted = (neighIndexShifted + (self.nNextNeighborsPerSite // 2)) % self.nNextNeighborsPerSite
      return previousNeighborsLastIndex + oppositeNeightShifted
    else:
      logger.error(f"Neighbor index out of range {neigh}")
      return None

  def __chooseInterlatticeParity(self, matrixNeighbor: sp.Matrix, matrixOppositeNeighbor: sp.Matrix) -> sp.Matrix:
    """
    Checks whether lattice inversion i.e. change of pairing AB -> BA, shall be odd or even.

    Modifies matrixOppositeNeighbor in-place to match appropriate sign.
    """

    # If both matrices are zero, it means that pauli exclusion will always be satisfied, but there is
    # no pairing in this channel.
    if self.__isZeroMatrix(matrixNeighbor) and self.__isZeroMatrix(matrixOppositeNeighbor):
      return sp.zeros(*sp.shape(matrixNeighbor))

    # Check whether inversion in real space should be even or odd to satisfy fermionic antisymmetry
    # i.e. Pauli exclusion principle.

    # Lattice part is symmetric under inversion
    isLatticeEvenPauliPrincipleSatisfied = self.__fermionicAntisymmetryCheckRealSpace(
      matrixNeighbor, matrixOppositeNeighbor
    )

    # Lattice part is antisymmetric under inversion
    isLatticeOddPauliPrincipleSatisfied = self.__fermionicAntisymmetryCheckRealSpace(
      matrixNeighbor, -matrixOppositeNeighbor
    )

    if isLatticeEvenPauliPrincipleSatisfied and isLatticeOddPauliPrincipleSatisfied:
      # This should not happen
      logger.warning("Fermionic symmetry not preserved")
      display(matrixNeighbor)
      display(matrixOppositeNeighbor)
    elif isLatticeEvenPauliPrincipleSatisfied:
      logger.info("Lattice-even parity satisfies antisymmetry")
      return matrixOppositeNeighbor
    elif isLatticeOddPauliPrincipleSatisfied:
      logger.info("Lattice-odd pairty should be multiplied by -1")
      return -matrixOppositeNeighbor
    else:
      logger.warning("Both symmetric and antisymmetric parts exist")
      return sp.zeros(*sp.shape(matrixNeighbor))

  # def __conjugateInterlatticeCouplings(self, deltaMatrix: sp.Matrix) -> sp.Matrix:

  #   for spin1 in range(self.nSpins):
  #     for spin2 in range(self.nSpins):
  #       for lat1 in range(self.nSublats):
  #         for lat2 in range(lat1, self.nSublats):
  #           sliceStartRow = spin1 * self.nSublats * self.nOrbitals + lat1 * self.nOrbitals
  #           sliceEndRow = sliceStartRow + self.nOrbitals

  #           sliceStartCol =
  #           deltaMatrix[]
