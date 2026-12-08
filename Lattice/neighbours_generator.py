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

import io
import logging
import math
import pathlib
from dataclasses import dataclass
from typing import Callable, TextIO

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from matplotlib.collections import LineCollection

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
NEIGHBOURS_F90 = REPO_ROOT / "SRC" / "physical" / "src" / "neighbours.f90"
PLOTS_DIR = REPO_ROOT / "Plots"

SHORT_RANGE_RADIUS = 4  # |r|^2 < 4: onsite, nearest (|r|^2 = 1) and next-nearest (|r|^2 = 3) neighbours
LONG_RANGE_RADIUS = 80  # All neighbours with |r|^2 < 80

logger = logging.getLogger(__name__)

Radii = dict[int, list[sp.Matrix]]


@dataclass
class NeighbourTables:
  """
  All pairing vectors with |r|^2 < radiusCutoff, ordered by radius and, within a shell, by the polar angle.
  Indices point into `vectors`.
  """

  vectors: list[sp.Matrix]
  intralat: list[int]
  interlatForward: list[int]
  interlatBackward: list[int]


@dataclass(frozen=True)
class Shell:
  """
  A single coordination shell, i.e. all pairing vectors of equal length |r|^2.

  index: Shell number, counted over the merged A-A and A-B radii, starting from 0 for onsite pairing.
  radiusSquared: |r|^2 in units of the nearest-neighbour distance.
  isIntralattice: True for A-A shells (|r|^2 = 0 mod 3), False for A-B shells (|r|^2 = 1 mod 3).
  vectors: Pairing vectors ordered by the polar angle in (-pi, pi], as in neighbours.f90.
           For an A-B shell these are the "forward" vectors (from sublattice lat to lat + 1).
  fortranIndices: Indices of PAIRING_VECTORS (and of the neighbour column of the gamma output files)
                  keyed by the sublattice class c = MODULO(col_sublattice - row_sublattice, 3), as in COMPUTE_SC.
                  The k-th entry corresponds to the k-th vector of `vectors`:
                    intralattice shell: {0: intralattice indices},
                    interlattice shell: {1: backward indices (-vectors[k]), 2: forward indices (+vectors[k])}.
  """

  index: int
  radiusSquared: int
  isIntralattice: bool
  vectors: tuple[sp.Matrix, ...]
  fortranIndices: dict[int, tuple[int, ...]]


class NeighboursGenerator:
  """
  Generates N-th nearest neighbours on a honeycomb (graphene-like) lattice and writes
  the corresponding pairing tables to neighbours.f90.

  Distances are measured in units of the nearest-neighbour (A-B) distance; all radii are
  stored as integers equal to |r|^2.
  """

  # Hexagonal lattice basis vectors
  A1 = sp.Matrix([sp.sqrt(3), 0])
  A2 = sp.Matrix([sp.sqrt(3) / sp.S(2), sp.Rational(3, 2)])

  # Vectors from sublattice A (lat) to sublattice B (lat + 1). They must match the phases used in
  # COMPUTE_NEAREST_EVEN_HOPPING (utilities.f90), i.e. block (lat, lat + 1) ~ exp(i k * d) with
  # d in {(0, 1), (sqrt(3)/2, -1/2), (-sqrt(3)/2, -1/2)}. These define the "forward" interlattice pairings.
  D1 = sp.Matrix([0, 1])
  D2 = sp.Matrix([sp.sqrt(3) / sp.S(2), -sp.Rational(1, 2)])
  D3 = sp.Matrix([-sp.sqrt(3) / sp.S(2), -sp.Rational(1, 2)])

  CHUNK_SIZE = 100  # Maximal number of items in a single Fortran PARAMETER array chunk

  def __init__(self, gridSize: int = 10):
    """
    Parameters:
    gridSize (int): Lattice sites i * a1 + j * a2 with i, j in [-gridSize, gridSize] are generated.
    """
    self.gridSize = gridSize
    self.radiiA: Radii = {}
    self.radiiB: Radii = {}

  def generateRadii(self) -> tuple[Radii, Radii]:
    """
    Generates the lattice and groups the atoms into coordination shells, sorting the vectors
    within every shell by their polar angle in (-pi, pi].
    Returns (radiiA, radiiB): dictionaries mapping |r|^2 to the list of sympy vectors pointing from
    the central A atom to the A (same sublattice) or B (opposite sublattice) atoms at that radius.
    """
    self.radiiA = {}
    self.radiiB = {}

    for i in range(-self.gridSize, self.gridSize + 1):
      for j in range(-self.gridSize, self.gridSize + 1):
        vecAA = i * self.A1 + j * self.A2
        vecAB = vecAA + self.D1
        self.radiiA.setdefault(self.__getSameSublatCircle(i, j), []).append(vecAA)
        self.radiiB.setdefault(self.__getOppositeSublatCircle(i, j), []).append(vecAB)

    self.__sortVectorsByPhase(self.radiiA)
    self.__sortVectorsByPhase(self.radiiB)

    return self.radiiA, self.radiiB

  def getShell(self, shellIndex: int) -> Shell:
    """
    Returns the shellIndex-th coordination shell, counting the distinct radii of both A-A and A-B
    pairings in ascending order, with shell 0 being the onsite pairing.

    Parameters:
    shellIndex (int): Number of the shell (0: onsite, 1: nearest neighbours, 2: next-nearest neighbours, ...).
    """
    if shellIndex < 0:
      raise ValueError(f"shellIndex has to be non-negative, got {shellIndex}")
    self.__ensureRadii()

    maxCompleteRadius = self.__getMaxCompleteRadius()
    completeRadii = sorted(radius for radius in set(self.radiiA) | set(self.radiiB) if radius < maxCompleteRadius)
    if shellIndex >= len(completeRadii):
      raise ValueError(
        f"Shell {shellIndex} is not guaranteed to be complete for gridSize = {self.gridSize} "
        f"(only {len(completeRadii)} complete shells). Increase gridSize."
      )

    radius = completeRadii[shellIndex]
    # A-A radii are divisible by 3 and A-B radii are 1 mod 3, so a radius never belongs to both.
    isIntralattice = radius in self.radiiA
    vectors = tuple(self.radiiA[radius] if isIntralattice else self.radiiB[radius])
    nVectors = len(vectors)

    # The shell has the largest radius of the table, hence its pairings are the last ones of every list.
    tables = self.buildNeighbourTables(radius + 1)
    if isIntralattice:
      fortranIndices = {0: tuple(tables.intralat[-nVectors:])}
    else:
      fortranIndices = {
        1: tuple(tables.interlatBackward[-nVectors:]),
        2: tuple(tables.interlatForward[-nVectors:]),
      }

    for sublatticeClass, indices in fortranIndices.items():
      sign = -1 if sublatticeClass == 1 else 1
      assert len(indices) == nVectors
      assert all(tables.vectors[idx] == sign * vec for idx, vec in zip(indices, vectors)), (
        f"Pairing vectors of shell {shellIndex} are inconsistent with the neighbour tables"
      )

    return Shell(
      index=shellIndex,
      radiusSquared=radius,
      isIntralattice=isIntralattice,
      vectors=vectors,
      fortranIndices=fortranIndices,
    )

  def plotLattice(
    self,
    radiusCutoff: int | None = None,
    showShells: bool = True,
    fileName: str | None = None,
    show: bool = False,
  ) -> tuple[plt.Figure, plt.Axes]:
    """
    Plots the lattice: sublattice A in black, sublattice B in blue, central atom in red, nearest-neighbour
    bonds as black lines. Optionally draws the coordination shells (A-A in cyan, A-B in orange)
    and the cutoff radius (thick red circle).

    Parameters:
    radiusCutoff (int | None): |r|^2 of the cutoff circle; not drawn if None.
    showShells (bool): Whether to draw circles for all coordination shells.
    fileName (str | None): If given, the figure is saved to Plots/<fileName>.
    show (bool): Whether to call plt.show().
    """
    self.__ensureRadii()

    vecsA = np.array([self.__toNumpy(v) for vectors in self.radiiA.values() for v in vectors])
    vecsB = np.array([self.__toNumpy(v) for vectors in self.radiiB.values() for v in vectors])
    bondsDirs = [self.__toNumpy(d) for d in (self.D1, self.D2, self.D3)]

    fig, ax = plt.subplots(figsize=(8, 8), constrained_layout=True)

    # Bonds: every A atom is connected to its three B neighbours
    segments = [(vec, vec + d) for vec in vecsA for d in bondsDirs]
    ax.add_collection(LineCollection(segments, colors="black", linewidths=0.5, zorder=1))

    ax.scatter(vecsA[:, 0], vecsA[:, 1], c="black", s=15, zorder=3)
    ax.scatter(vecsB[:, 0], vecsB[:, 1], c="blue", s=15, zorder=3)
    ax.scatter([0.0], [0.0], c="red", s=50, zorder=4)

    origin = (0.0, 0.0)
    if showShells:
      for radius in self.radiiA.keys():
        ax.add_patch(plt.Circle(origin, np.sqrt(float(radius)), fill=False, color="cyan", linewidth=0.5, zorder=2))
      for radius in self.radiiB.keys():
        ax.add_patch(plt.Circle(origin, np.sqrt(float(radius)), fill=False, color="orange", linewidth=0.5, zorder=2))

    if radiusCutoff is not None:
      ax.add_patch(plt.Circle(origin, np.sqrt(float(radiusCutoff)), fill=False, color="red", linewidth=3, zorder=5))

    ax.set_axis_off()
    ax.set_aspect("equal")
    ax.autoscale_view()

    if fileName is not None:
      PLOTS_DIR.mkdir(parents=True, exist_ok=True)
      outputPath = PLOTS_DIR / fileName
      fig.savefig(outputPath, dpi=300)
      logger.info(f"Lattice plot saved to {outputPath}")
    if show:
      plt.show()

    return fig, ax

  def generateFortran(
    self,
    shortRangeRadius: int = SHORT_RANGE_RADIUS,
    longRangeRadius: int = LONG_RANGE_RADIUS,
    path: pathlib.Path = NEIGHBOURS_F90,
  ) -> None:
    """
    Regenerates the neighbour tables in neighbours.f90: the SHORT_RANGE (#ifndef LONG_RANGE_PAIRING) block
    with all pairings |r|^2 < shortRangeRadius and the LONG_RANGE (#ifdef LONG_RANGE_PAIRING) block
    with all pairings |r|^2 < longRangeRadius.
    """
    self.__replaceBetweenDirectives(
      path, "#ifndef LONG_RANGE_PAIRING", self.__generateNeighboursFortran(shortRangeRadius)
    )
    self.__replaceBetweenDirectives(
      path, "#ifdef LONG_RANGE_PAIRING", self.__generateNeighboursFortran(longRangeRadius)
    )

  """ ========== HELPERS =========="""

  @staticmethod
  def __getSameSublatCircle(i: int, j: int) -> int:
    """|i*a1 + j*a2|^2"""
    return 3 * (i * i + j * j + i * j)

  @staticmethod
  def __getOppositeSublatCircle(i: int, j: int) -> int:
    """|i*a1 + j*a2 + d1|^2 with d1 = (0, 1) equals |i*a1 + j*a2|^2 + 3*j + 1"""
    return NeighboursGenerator.__getSameSublatCircle(i, j) + 3 * j + 1

  def __getMaxCompleteRadius(self) -> int:
    """
    Largest |r|^2 bound below which every shell is guaranteed to be complete for the current grid.
    Any lattice vector outside the grid has max(|i|, |j|) >= gridSize + 1, hence
    |r|^2 >= 9/4 (gridSize + 1)^2, and the B atoms are shifted by at most |d1| = 1.
    """
    return math.floor((1.5 * (self.gridSize + 1) - 1) ** 2)

  def __ensureRadii(self) -> None:
    if not self.radiiA or not self.radiiB:
      self.generateRadii()

  @staticmethod
  def __toNumpy(vec: sp.Matrix) -> np.ndarray:
    return np.array(vec.tolist(), dtype=np.float64).flatten()

  @staticmethod
  def __getPhases(vectors: list[sp.Matrix]) -> list[sp.Expr]:
    return [sp.atan2(vec[1], vec[0]) for vec in vectors]

  @staticmethod
  def __sortVectorsByPhase(radii: Radii) -> None:
    """Sorts, in place, the vectors within every shell by their polar angle in (-pi, pi]."""
    for radius, vectors in radii.items():
      phases = NeighboursGenerator.__getPhases(vectors)
      radii[radius] = [vec for _, vec in sorted(zip(phases, vectors), key=lambda pair: float(pair[0]))]

  def buildNeighbourTables(self, radiusCutoff: int) -> NeighbourTables:
    """
    Collects all pairing vectors with |r|^2 < radiusCutoff, ordered by radius and, within a shell,
    by the polar angle. For every A-B shell the "forward" vectors are followed by the "backward" (B-A)
    ones, obtained by flipping the sign.
    """
    if radiusCutoff > self.__getMaxCompleteRadius():
      raise ValueError(
        f"radiusCutoff = {radiusCutoff} exceeds {self.__getMaxCompleteRadius()}, "
        f"the largest radius fully covered by gridSize = {self.gridSize}. Increase gridSize."
      )
    self.__ensureRadii()

    tables = NeighbourTables(vectors=[], intralat=[], interlatForward=[], interlatBackward=[])

    # A-A radii are divisible by 3 and A-B radii are 1 mod 3, so a radius never belongs to both.
    for radius in range(radiusCutoff):
      if radius in self.radiiA:
        logger.debug(f"Found AA pairing for radius {radius}")
        for vec in self.radiiA[radius]:
          tables.intralat.append(len(tables.vectors))
          tables.vectors.append(vec)
      elif radius in self.radiiB:
        logger.debug(f"Found AB pairing for radius {radius}")
        for vec in self.radiiB[radius]:
          tables.interlatForward.append(len(tables.vectors))
          tables.vectors.append(vec)
        for vec in self.radiiB[radius]:
          tables.interlatBackward.append(len(tables.vectors))
          tables.vectors.append(-vec)

    return tables

  @staticmethod
  def __fortranReal64(value: sp.Expr) -> str:
    if value.is_Integer:
      return f"{int(value)}.0d0"
    return sp.fcode(value, precision=16, source_format="free", standard=2008)

  @staticmethod
  def __writeChunkedParameterArray(
    f: TextIO,
    name: str,
    typeSpec: str,
    values: list,
    formatItem: Callable[[object], str],
    chunkSize: int,
    declaration: str,
    valuesPerItem: int = 1,
    reshapeShape: str | None = None,
  ) -> None:
    """
    Generates chunked PARAMETER arrays and a final PARAMETER array assembled from them.

    `values` contains the original logical elements.
    `formatItem` converts one logical element into Fortran source.
    `valuesPerItem` is the number of scalar values represented by each logical element.
    `declaration` specifies the final array's dimensions.
    `reshapeShape`, if supplied, wraps the final constructor in RESHAPE.
    """
    chunks = [values[i : i + chunkSize] for i in range(0, len(values), chunkSize)]
    partNames = []
    partSizes = []

    for chunkIndex, chunk in enumerate(chunks, start=1):
      partName = f"{name}_DATA_{chunkIndex}"
      partSize = len(chunk) * valuesPerItem
      partNames.append(partName)
      partSizes.append(partSize)

      print(f"{typeSpec}, PARAMETER :: {partName}({partSize}) = [ &", file=f)
      for i, item in enumerate(chunk):
        suffix = ", &" if i < len(chunk) - 1 else "]"
        print(29 * " " + formatItem(item) + suffix, file=f)
      print(file=f)

    if reshapeShape is None:
      print(f"{typeSpec}, PARAMETER :: {name}{declaration} = [ &", file=f)
      closing = "]"
    else:
      print(f"{typeSpec}, PARAMETER :: {name}{declaration} = RESHAPE([ &", file=f)
      closing = f"], {reshapeShape})"

    for i, (partName, partSize) in enumerate(zip(partNames, partSizes)):
      suffix = ", &" if i < len(partNames) - 1 else closing
      print(29 * " " + f"({partName}(I), I=1,{partSize})" + suffix, file=f)
    print(file=f)

  def __generateNeighboursFortran(self, radiusCutoff: int) -> str:
    """Returns the Fortran declarations of all neighbour tables for pairings with |r|^2 < radiusCutoff."""
    tables = self.buildNeighbourTables(radiusCutoff)
    vectors, intralat, forward, backward = (
      tables.vectors,
      tables.intralat,
      tables.interlatForward,
      tables.interlatBackward,
    )

    nAllNeighboursPerUnitCell = len(intralat) + len(forward) + len(backward) - 1
    nIntralatPairings = len(intralat) - 1
    nInterlatPairings = len(forward) + len(backward)

    # Consistency checks of the generated data
    assert len(vectors) == nAllNeighboursPerUnitCell + 1
    assert len(forward) == len(backward) == nInterlatPairings // 2
    assert intralat[0] == 0 and vectors[0] == sp.zeros(2, 1), "Onsite pairing has to be the 0-th neighbour"
    assert all(vectors[b] == -vectors[f] for f, b in zip(forward, backward))

    f = io.StringIO()
    print("INTEGER(INT32), PRIVATE :: I", file=f)
    print(f"INTEGER(INT32), PARAMETER :: N_ALL_NEIGHBOURS_UNIT_CELL = {nAllNeighboursPerUnitCell}", file=f)
    print(f"INTEGER(INT32), PARAMETER :: N_INTRALAT_PAIRINGS = {nIntralatPairings}", file=f)
    print(f"INTEGER(INT32), PARAMETER :: N_INTERLAT_PAIRINGS = {nInterlatPairings}", file=f)
    print(file=f)

    for name, values, declaration in [
      ("GAMMA_INDEXING_INTRALAT", intralat, "(0:N_INTRALAT_PAIRINGS)"),
      ("GAMMA_INDEXING_INTERLAT_FORWARD", forward, "(N_INTERLAT_PAIRINGS / 2)"),
      ("GAMMA_INDEXING_INTERLAT_BACKWARD", backward, "(N_INTERLAT_PAIRINGS / 2)"),
    ]:
      self.__writeChunkedParameterArray(
        f=f,
        name=name,
        typeSpec="INTEGER(INT32)",
        values=values,
        formatItem=str,
        chunkSize=self.CHUNK_SIZE,
        declaration=declaration,
      )

    self.__writeChunkedParameterArray(
      f=f,
      name="PAIRING_VECTORS",
      typeSpec="REAL(REAL64)",
      values=vectors,
      formatItem=lambda vector: f"{self.__fortranReal64(vector[0])}, {self.__fortranReal64(vector[1])}",
      chunkSize=self.CHUNK_SIZE,
      valuesPerItem=2,
      declaration="(2, 0:N_ALL_NEIGHBOURS_UNIT_CELL)",
      reshapeShape="[2, N_ALL_NEIGHBOURS_UNIT_CELL + 1]",
    )
    return f.getvalue()

  @staticmethod
  def __replaceBetweenDirectives(path: pathlib.Path, openingDirective: str, body: str) -> None:
    """
    Replaces everything between the line `openingDirective` (e.g. "#ifdef LONG_RANGE_PAIRING")
    and the first following "#endif" line in `path` with `body`.
    """
    lines = path.read_text().splitlines(keepends=True)
    starts = [n for n, line in enumerate(lines) if line.strip() == openingDirective]
    if len(starts) != 1:
      raise RuntimeError(f"Expected exactly one '{openingDirective}' line in {path}, found {len(starts)}")
    start = starts[0]
    end = next((n for n in range(start + 1, len(lines)) if lines[n].strip() == "#endif"), None)
    if end is None:
      raise RuntimeError(f"No '#endif' found after '{openingDirective}' in {path}")
    if any(lines[n].lstrip().startswith("#if") for n in range(start + 1, end)):
      raise RuntimeError(f"Nested preprocessor block inside '{openingDirective}' in {path}")

    newLines = lines[: start + 1] + [body if body.endswith("\n") else body + "\n"] + lines[end:]
    path.write_text("".join(newLines))
    logger.info(f"Updated '{openingDirective}' block in {path}")
