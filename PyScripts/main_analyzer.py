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
import os
import pathlib
import re
import sys

from Analyzer.DataHandlers.data_reader import DataReader
from Analyzer.log_parser import LogParser
from Analyzer.Plotters.dispersion_plotter import DispersionPlotter
from Analyzer.Plotters.gamma_and_filling_plotter import GammaAndFillingPlotter

SCRATCH_PATH = os.getenv("SCRATCH")
REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent


class ColoredFormatter(logging.Formatter):
  """Custom formatter to add colors to log levels."""

  COLORS = {
    "DEBUG": "\033[36m",  # Cyan
    "INFO": "\033[34m",  # Blue
    "WARNING": "\033[33m",  # Yellow
    "ERROR": "\033[31m",  # Red
    "CRITICAL": "\033[35m",  # Magenta
    "RESET": "\033[0m",
  }

  def format(self, record):
    log_color = self.COLORS.get(record.levelname, self.COLORS["RESET"])
    record.levelname = f"{log_color}{record.levelname}{self.COLORS['RESET']}"
    return super().format(record)


file_handler = logging.FileHandler("analyzer.log")
file_handler.setFormatter(
  logging.Formatter("%(asctime)s - %(filename)s:%(funcName)s:%(lineno)s - %(levelname)s: %(message)s")
)

stream_handler = logging.StreamHandler()
stream_handler.setFormatter(
  ColoredFormatter("%(asctime)s - %(filename)s:%(funcName)s:%(lineno)s - %(levelname)s: %(message)s")
)

logging.basicConfig(
  level=logging.INFO,
  handlers=[file_handler, stream_handler],
)
logger = logging.getLogger(__name__)


def plotGammas():
  reader = DataReader(
    runsPath=os.path.join(
      SCRATCH_PATH, "KTO-SC", "KTO-BAND-E_Fermi_-50_J_SC_tuning_cooper_pair_hopping_0.1_same_signs"
    ),
    matchPattern="RUN_.*",
    sublattices=3,
    subbands=1,
    nBands=18,
    nAllNeighbours=12,
  )
  plotter = GammaAndFillingPlotter(material="KTO")
  xKeywords = ("t", "interaction_energies")
  gammasDf = reader.LoadGammas(xKeywords, realSpaceTransformed=False)
  chargesDf = reader.LoadFilling(xKeywords)

  logger.info(f"\n{gammasDf}")

  plotter.plotGammasTwoParam2d(
    gammasDf,
    chargesDf,
    xKeywords,
    firstXLabel=r"$T$ (K)",
    plotSecondX=False,
    secondXLabel=r"$n$",
    legendTitle=r"$\mu$ (meV)",
    yUnit=r"($\mu$eV)",
    plotRaw=True,
    continuousColor=True,
    yTicks=("linear", 4),
    xTicks=("linear", 5),
  )


def plotRealSpace():
  reader = DataReader(
    runsPath="/home/czarnecki/SCRATCH/KTO-SC/KTO-BAND-E_Fermi_J_SC_different_signs/RUN_E_Fermi_-10.0_Interaction_energies_-100.0",
    matchPattern="RUN_.*",
    sublattices=3,
    subbands=1,
    nBands=18,
    nAllNeighbours=12,
  )
  gammaDf = reader.LoadGamma(
    "/home/czarnecki/SCRATCH/KTO-SC/KTO-BAND-E_Fermi_J_SC_different_signs/RUN_E_Fermi_-10.0_Interaction_energies_-100.0",
    realSpaceTransformed=True,
  )
  # plotter = GammaAndFillingPlotter(material="KTO")
  # plotter.plotGammaRealSpace(gammaDf)


def plotRealSpaceTransformation():
  dispersionPlotter = DispersionPlotter(plotOutputPath=str(REPO_ROOT / "Plots"))
  dispersionPlotter.plotGammaKMap(
    "/home/czarnecki/SCRATCH/KTO-SC/KTO-E_Fermi_J_SC_different_signs/RUN_E_Fermi_-20.0_Interaction_energies_-100.0/",
    postfix="test",
    nBands=18,
    nSubbands=1,
  )


def plotDispersions():
  # TODO: Write a good checker with verbose output if
  # incorrect number of sublattices/subbands/nBands etc. was sepcified.
  reader = DataReader(
    runsPath=str(REPO_ROOT),
    matchPattern="RUN_.*",
    sublattices=3,
    subbands=1,
    nBands=18,
    nAllNeighbours=12,
  )
  dispersionPlotter = DispersionPlotter(plotOutputPath=str(REPO_ROOT / "Plots"))

  # Dispersion plots
  dispersionDf = reader.LoadDispersion(str(REPO_ROOT / "OutputData" / "Energies.dat"))
  dispersionPlotter.GetStatistics(dispersionDf)
  dispersionPlotter.plotCrossection(dispersionDf, 5000, "ky", 0.0, 2, False)
  dispersionPlotter.plotCrossection(dispersionDf, 5000, "kx", 0.0, 2, False)
  dispersionPlotter.plotFermiCrossection(dispersionDf, 30, 1.5, False)

  # #DOS plots
  # dosDf = reader.LoadDos(str(REPO_ROOT / "OutputData" / "DOS.dat"))
  # dispersionPlotter.plotDos(dosDf, 400.0, False, 0.1)

  # scGapDf = reader.LoadSuperconductingGap(str(REPO_ROOT / "OutputData" / "SuperconductingGap.dat"))
  # dispersionPlotter.plotSuperconductingGap(scGapDf, "", "")
  # dispersionPlotter.plotSuperconductingGapAngular(scGapDf, "", "")


def addMissingBandNumber():
  runsPath = os.path.join(SCRATCH_PATH, "STO-SC", "LAO-STO-E_Fermi_J_SC_NNN")
  matchPattern = "RUN_.*_J_SC_NNN_100.0"  # "RUN_.*"
  directories = [dir for dir in os.listdir(runsPath) if re.match(matchPattern, dir)]

  for dir in directories:
    gammaFile = None
    if os.path.exists(os.path.join(runsPath, dir, "OutputData", "Gamma_SC_final.dat")):
      gammaFile = os.path.join(runsPath, dir, "OutputData", "Gamma_SC_final.dat")
    else:
      gammaFile = os.path.join(runsPath, dir, "OutputData", "Gamma_SC_iter.dat")

    chargeFile = None
    if os.path.exists(os.path.join(runsPath, dir, "OutputData", "Charge_dens_final.dat")):
      chargeFile = os.path.join(runsPath, dir, "OutputData", "Charge_dens_final.dat")
    else:
      chargeFile = os.path.join(runsPath, dir, "OutputData", "Charge_dens_iter.dat")

    files = [gammaFile, chargeFile]
    for file in files:
      with open(file, "r+") as f:
        firstRow = True
        lines = f.readlines()
        f.seek(0)
        for line in lines:
          if firstRow:
            newLine = f"#band {line}\n"
            f.write(newLine)
            firstRow = False
          else:
            line = line.strip()
            if line:  # skip empty lines
              new_line = f"1  {line}\n"
              f.write(new_line)
            else:
              f.write("\n")
        f.truncate()


def analyzeLogs():
  logParser = LogParser()
  # df = logParser.getDivergentChunks("../log.log")
  df = logParser.getDivergentChunks(
    os.path.join(
      SCRATCH_PATH,
      "KTO-SC",
      "KTO-B_phi_B_J_SC_chunking_500_eps4",
      "RUN_B_phi_0.0_B_magnitude_5.0_E_Fermi_0.0",
      "log.log",
    )
  )
  logParser.plotDivergentChunks(df)


def main():
  import argparse

  parser = argparse.ArgumentParser(description="LAO-STO Analyzer")
  parser.add_argument("--dispersion", action="store_true", help="Plot dispersions")
  parser.add_argument("--gammas", action="store_true", help="Plot gammas")
  parser.add_argument("--real-space", action="store_true", help="Plot real space")
  parser.add_argument("--logs", action="store_true", help="Analyze logs")
  args = parser.parse_args()

  logger.info("Starting Analyzer")
  if args.dispersion:
    plotDispersions()
  if args.gammas:
    plotGammas()
  if args.real_space:
    plotRealSpace()
  if args.logs:
    analyzeLogs()
  if not (args.dispersion or args.gammas or args.real_space or args.logs):
    parser.print_help()


if __name__ == "__main__":
  main()
