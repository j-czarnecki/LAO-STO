import pytest
import sympy as sp

from Lattice.neighbours_generator import SHORT_RANGE_RADIUS, NeighboursGenerator


class TestNeighboursGenerator:
  def setup_class(self):
    self.generator = NeighboursGenerator()

  @pytest.mark.parametrize(
    "shellIndex, radiusSquaredExpected, isIntralatticeExpected, fortranIndicesExpected",
    [
      # Same indexing as the SHORT_RANGE block of neighbours.f90
      (0, 0, True, {0: (0,)}),
      (1, 1, False, {1: (4, 5, 6), 2: (1, 2, 3)}),
      (2, 3, True, {0: (7, 8, 9, 10, 11, 12)}),
    ],
  )
  def test_getShell_short_range(
    self,
    shellIndex: int,
    radiusSquaredExpected: int,
    isIntralatticeExpected: bool,
    fortranIndicesExpected: dict[int, tuple[int, ...]],
  ):
    shell = self.generator.getShell(shellIndex)
    assert shell.index == shellIndex
    assert shell.radiusSquared == radiusSquaredExpected
    assert shell.isIntralattice == isIntralatticeExpected
    assert shell.fortranIndices == fortranIndicesExpected

    tables = self.generator.buildNeighbourTables(SHORT_RANGE_RADIUS)
    assert len(tables.vectors) == 13

  @pytest.mark.parametrize("shellIndex", range(0, 20))
  def test_getShell_indices_independent_of_cutoff(self, shellIndex: int):
    """Tables are ordered by radius, so a shell has the same indices for any cutoff that contains it."""
    shell = self.generator.getShell(shellIndex)
    for radiusCutoff in (shell.radiusSquared + 1, shell.radiusSquared + 10, 80):
      tables = self.generator.buildNeighbourTables(radiusCutoff)
      for sublatticeClass, indices in shell.fortranIndices.items():
        sign = -1 if sublatticeClass == 1 else 1
        for idx, vector in zip(indices, shell.vectors):
          assert tables.vectors[idx] == sign * vector

  @pytest.mark.parametrize("shellIndex", range(0, 20))
  def test_getShell_classes(self, shellIndex: int):
    shell = self.generator.getShell(shellIndex)
    assert shell.isIntralattice == (shell.radiusSquared % 3 == 0)
    assert set(shell.fortranIndices) == ({0} if shell.isIntralattice else {1, 2})
    for vector in shell.vectors:
      assert sp.simplify(vector.dot(vector) - shell.radiusSquared) == 0

  def test_getShell_invalid(self):
    with pytest.raises(ValueError):
      self.generator.getShell(-1)
    with pytest.raises(ValueError):
      NeighboursGenerator(gridSize=1).getShell(50)
