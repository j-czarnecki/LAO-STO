import logging
import os
import pathlib
import subprocess
from dataclasses import dataclass
from typing import Callable

import pytest

from Analyzer.DataHandlers.data_reader import DataReader
from Analyzer.Plotters.dispersion_plotter import DispersionPlotter
from Lattice.neighbours_generator import NeighboursGenerator
from Runner.output_mocker import OutputMocker
from Runner.runner import ProgramBinary, Runner
from Runner.simulation_builder import BasisMode, NeighbourMode, SimulationBuilder

SCRATCH_PATH = os.getenv("SCRATCH")
HOME_PATH = os.getenv("HOME")
REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent

E_FERMI = -50.0  # meV

logger = logging.getLogger(__name__)

GammaMock = Callable[[int, int, int, int], complex]
"""Mocked band-basis gap: (band, iBand, jBand, neigh) -> Gamma value."""


def gammaMockedFlat(band: int, iBand: int, jBand: int, neigh: int) -> complex:
  """
  Keeping the dependence effectively flat to check that a constant gap is reproduced
  by a pure onsite pairing.
  Small offset is needed to avoid numerical artifacts that destroy the integration precision.
  """
  gammasList = [0.2, 0.1999, 0.1998, 0.1997]

  if iBand == jBand:
    if iBand < len(gammasList):
      return gammasList[iBand] + 0j
    else:
      return min(gammasList) + 0j
  else:
    return 0j


def gammaMockedSlowlyVaryingProportionalToDos(band: int, iBand: int, jBand: int, neigh: int) -> complex:
  """
  Band-dependent gap: differences between bands require pairing beyond onsite.
  The gaps are ordered proportionally to the DOS contribution of a given band, mocking an output of
  simple intraband pairing.
  This means that the Fermi surfaces around $\Gamma$ point have lowest SC gaps, whereas the outermost band
  has the bigest effective gap amplitude.
  This is however not consistent with typical real-space pairing, as it would have rendered maximal SC gap around $\Gamma$ point.
  Such an incompatibility necessitates Fourier transform taking into the account extremely far neighbours and
  with visible differences between the gap from helical k-space description and transformed, spin-orbital, real-space one.
  """

  gammasList = [0.2, 0.199, 0.196, 0.195]

  if iBand == jBand:
    if iBand < len(gammasList):
      return gammasList[iBand] + 0j
    else:
      return min(gammasList)
  else:
    return 0j


def gammaMockedSlowlyVaryingInverselyProportionalToDos(band: int, iBand: int, jBand: int, neigh: int) -> complex:
  """
  Band-dependent gap: differences between bands require pairing beyond onsite.
  The gaps are ordered inversely proportionally to the DOS contribution of a given band, mocking an output of
  simple real-space pairing. The "virtual" underlying range of this pairing is proportional to the differences between gaps defined on each band i.e.
  bigger SC splitting on neighbouring (in a k-space sense) bands, could be imagined as triggered by longer-range real space pairing.
  This means that the Fermi surfaces around $\Gamma$ point have highest SC gaps, whereas the outermost band
  has the lowest effective gap amplitude.
  Such a gap should be reasonable reproduced by a finite number of neighbours taken into the account in the Fourier transform.
  """

  gammasList = [0.195, 0.196, 0.199, 0.2]
  if iBand == jBand:
    if iBand < len(gammasList):
      return gammasList[iBand] + 0j
    else:
      return max(gammasList) + 0j
  else:
    return 0j


def gammaMockedFromSimulationInverselyProportionalToDos(band: int, iBand: int, jBand: int, neigh: int) -> complex:
  """
  Band-dependent gap: differences between bands require pairing beyond onsite.
  The gaps are ordered inversely proportionally to the DOS contribution of a given band, mocking an output of
  simple real-space pairing. The "virtual" underlying range of this pairing is proportional to the differences between gaps defined on each band i.e.
  bigger SC splitting on neighbouring (in a k-space sense) bands, could be imagined as triggered by longer-range real space pairing.
  This means that the Fermi surfaces around $\Gamma$ point have highest SC gaps, whereas the outermost band
  has the lowest effective gap amplitude.
  Such a gap should be reasonable reproduced by a finite number of neighbours taken into the account in the Fourier transform.
  """

  gammasList = [0.57537, 0.48178, 0.18552, 0.18344]
  if iBand == jBand:
    if iBand < len(gammasList):
      return gammasList[iBand] + 0j
    else:
      return 0.11943 + 0j
  else:
    return 0j


@dataclass(frozen=True)
class TransformCase:
  name: str  # pytest id; also defines the run directory name
  gammaMock: GammaMock
  neighbourMode: NeighbourMode
  # |r|^2 cutoff (exclusive) of the LONG_RANGE_PAIRING neighbour tables written to neighbours.f90
  maximumLongRangeRadiusSquared: int = 10


TRANSFORM_CASES = [
  TransformCase("constant_gap", gammaMockedFlat, NeighbourMode.SHORT_RANGE),
  TransformCase("constant_gap_long_range_neighbours", gammaMockedFlat, NeighbourMode.LONG_RANGE),
  TransformCase(
    "slowly_varying_gap_proportional_to_dos_long_range_neighbours",
    gammaMockedSlowlyVaryingProportionalToDos,
    NeighbourMode.LONG_RANGE,
  ),
  TransformCase(
    "slowly_varying_gap_inversely_proportional_to_dos_long_range_neighbours",
    gammaMockedSlowlyVaryingInverselyProportionalToDos,
    NeighbourMode.LONG_RANGE,
  ),
  TransformCase(
    "from_simulation_gap_long_range_neighbours",
    gammaMockedFromSimulationInverselyProportionalToDos,
    NeighbourMode.LONG_RANGE,
    maximumLongRangeRadiusSquared=80,
  ),
]


class TestPostprocessing:
  def setup_method(self):
    self.runner: Runner = Runner()
    self.builder: SimulationBuilder = SimulationBuilder()
    self.material: str = "KTO"

  @pytest.mark.parametrize("case", [pytest.param(c, id=c.name) for c in TRANSFORM_CASES])
  def test_transform_helical_to_spin_orbital(self, case: TransformCase):
    """
    This test aims to check whether superconducting gap induced by the order parameter
    Gamma_SC_final.dat interpreted in the BAND_BASIS and
    the Gamma_real_space_transformed.dat based on this Gamma_SC_final.dat,
    interpreted in the real space and spin-orbital basis, are the same up to a tolerance.

    STEPS:
    1. Mock Gamma_SC_final.dat in BAND_BASIS using case.gammaMock and regenerate neighbours.f90
       with all pairings |r|^2 < case.maximumLongRangeRadiusSquared in the LONG_RANGE_PAIRING block.
    2. Compile with BASIS_MODE=TRANSFORM_BASIS, transform to real space and compute the SC gap (reference).
    3. Make the transformed Gamma the new Gamma_SC_final.dat.
    4. Compile with BASIS_MODE=SPIN_ORBITAL_BASIS and compute the SC gap from the transformed Gamma.
    """
    testDir = os.path.join(str(REPO_ROOT), "test", f"test_transform_helical_to_spin_orbital_{case.name}")
    plotsDir, outputDataDir = self.__createTestDirStructure(testDir)

    outputMocker = OutputMocker(outputPath=testDir, nOrbs=3, nBands=1, nSublats=3)
    outputMocker.mockChargeOutput()
    outputMocker.mockGammaOutput(case.gammaMock)

    # Neighbour tables have to be regenerated before compilation
    NeighboursGenerator().generateFortran(longRangeRadius=case.maximumLongRangeRadiusSquared)

    # Both transform the gap and compute the SC gap in the helical basis
    self.builder.buildPostprocess(BasisMode.TRANSFORM, case.neighbourMode)
    self.runner.createInputNml(self.material, [("physical_params", "E_Fermi", E_FERMI)])
    self.runner.createPostInputNml([
      ("transformation_calculation", "enable_transformation_calc", True),
      ("transformation_calculation", "path_to_run_dir_transformation", os.path.join(testDir, "")),
      ("sc_gap_calculation", "enable_sc_gap_calc", True),
      ("sc_gap_calculation", "path_to_run_dir_sc_gap", os.path.join(testDir, "")),
    ])
    self.runner.createSbatchInput(testDir, ProgramBinary.POST_LAO_STO)
    logger.info("Running transformation")
    subprocess.run(["sbatch", "--wait", "job.sh"], check=True)

    self.__readAndPlotScGap(testDir, plotsDir, "helical")
    self.__renameTransformationFiles(outputDataDir)

    # Now calculate the gap after Fourier transform in the spin-orbital basis
    self.builder.buildPostprocess(BasisMode.SPIN_ORBITAL, case.neighbourMode)
    self.runner.createInputNml(
      self.material,
      [
        ("physical_params", "E_Fermi", E_FERMI),
        # To avoid reader error when interaction name does not match the basis mode
        ("physical_params", "interaction_names", "nearest_intra-orb_opposite-spin"),
        ("physical_params", "cooper_pair_hopping_names", "interorbital"),
      ],
    )
    self.runner.createPostInputNml([
      ("sc_gap_calculation", "enable_sc_gap_calc", True),
      ("sc_gap_calculation", "path_to_run_dir_sc_gap", os.path.join(testDir, "")),
    ])
    logger.info("Running SC gap calculation")
    subprocess.run(["sbatch", "--wait", "job.sh"], check=True)

    self.__readAndPlotScGap(testDir, plotsDir, "spin_orbital")

    logger.info("Test finished")

  def __createTestDirStructure(self, testDir: str) -> tuple[str, str]:
    plotsDir = os.path.join(testDir, "Plots")
    outputDataDir = os.path.join(testDir, "OutputData")
    os.makedirs(outputDataDir, exist_ok=True)
    os.makedirs(plotsDir, exist_ok=True)
    os.chdir(testDir)
    return plotsDir, outputDataDir

  def __readAndPlotScGap(self, testDir: str, plotsDir: str, postfix: str):
    reader: DataReader = DataReader(
      runsPath=testDir,
      matchPattern="RUN_.*",
      sublattices=3,
      subbands=1,
      nBands=18,
      nAllNeighbours=12,
    )
    dispersionPlotter: DispersionPlotter = DispersionPlotter(plotOutputPath=plotsDir)

    scGapDf = reader.LoadSuperconductingGap(str(os.path.join(testDir, "OutputData", "SuperconductingGap.dat")))
    dispersionPlotter.plotSuperconductingGap(scGapDf, postfix, "")
    dispersionPlotter.plotSuperconductingGapAngular(scGapDf, postfix, "")

  def __renameTransformationFiles(self, outputDataDir: str):
    # Save the original file for comparison and make the real-space transformed the new input
    os.rename(os.path.join(outputDataDir, "Gamma_SC_final.dat"), os.path.join(outputDataDir, "Gamma_SC_helical.dat"))
    os.rename(
      os.path.join(outputDataDir, "SuperconductingGap.dat"),
      os.path.join(outputDataDir, "SuperconductingGap_helical.dat"),
    )
    os.rename(
      os.path.join(outputDataDir, "Gamma_real_space_transformed.dat"), os.path.join(outputDataDir, "Gamma_SC_final.dat")
    )
