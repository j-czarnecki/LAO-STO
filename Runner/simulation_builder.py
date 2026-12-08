import logging
import os
import pathlib
import subprocess
import sys
from enum import Enum, auto

SCRATCH_PATH = os.getenv("SCRATCH")
HOME_PATH = os.getenv("HOME")
REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent

logger = logging.getLogger(__name__)


class BasisMode(Enum):
  """
  Determines the compilation flag of Fortran SRC.
  It changes arrays' dimensions and integrand for Romberg methods.
  """

  SPIN_ORBITAL = auto()
  HELICAL = auto()
  TRANSFORM = auto()


class NeighbourMode(Enum):
  """
  Determines the basis that should be take during Fourier transform
  of order parameter to real space.
  """

  SHORT_RANGE = auto()  #  Nearest and next-to-nearest neighbours
  LONG_RANGE = auto()  #  All neighbours up to 6-th coordination zone.


class SimulationBuilder:
  def __init__(self):
    pass

  def buildSelfConsistent(self, basisMode: BasisMode):
    """
    Builds self consistent calculation with approriate flags
    that determine integrand function.
    """

    if basisMode == BasisMode.TRANSFORM:
      logger.error("Basis transformation is not available in self-consistent calculation.")
      raise Exception("Basis transformation is not available in self-consistent calculation.")

    initialDir = os.getcwd()
    os.chdir(REPO_ROOT)

    basisModeFlag = self.__getBasisModeFlag(basisMode)
    subprocess.run(["make clean", f"make BASIS_MODE={basisModeFlag}"])

    os.chdir(initialDir)

  def buildPostprocess(self, basisMode: BasisMode, neighMode: NeighbourMode):
    """
    Builds postprocessing application with approriate flags determining integrand function
    and number of neighbours taken into account during Fourier transformation.
    """
    initialDir = os.getcwd()
    os.chdir(REPO_ROOT)

    logger.info(f"initialDir: {initialDir}")
    logger.info(f"repor root: {REPO_ROOT}")
    logger.info(f"Current dir: {os.getcwd()}")

    basisModeFlag = self.__getBasisModeFlag(basisMode)
    subprocess.run(["make clean"], shell=True, check=True)
    subprocess.run(
      [
        f"make post BASIS_MODE={basisModeFlag} {'' if neighMode == NeighbourMode.SHORT_RANGE else 'LONG_RANGE_PAIRING=TRUE'}",
      ],
      shell=True,
      check=True,
    )

    os.chdir(initialDir)

  """ ========== HELPERS =========="""

  def __getBasisModeFlag(self, mode: BasisMode) -> str:
    if mode == BasisMode.SPIN_ORBITAL:
      return "SPIN_ORBITAL_BASIS"
    elif mode == BasisMode.HELICAL:
      return "HELICAL_BASIS"
    elif mode == BasisMode.TRANSFORM:
      return "TRANSFORM_BASIS"
    else:
      logger.error(f"Unsuported basis mode: {mode}")
