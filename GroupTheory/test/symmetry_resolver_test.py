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


import pytest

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
