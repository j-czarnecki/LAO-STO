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

import itertools
import logging
import os
import re

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, PowerNorm
from scipy.interpolate import griddata

logger = logging.getLogger(__name__)


# TODO: this class should be improved to be more general and possibly plot more symmetries of gamma
# self.eMinimal should not be used, as all energies must be calculated with respect to E_Fermi
class GammaAndFillingPlotter:
  def __init__(
    self,
    material: str,
    plotOutputPath: str = "./Plots",
    eMinimal: float = 0,
    nSublats: int = 2,
  ):
    self.eMinimal = eMinimal
    self.material = material
    self.plotOutputPath = plotOutputPath
    self.nSublats = nSublats
    self.a_tilde = self.__getMaterialsLatticeConstant(self.material)
    self.symmetryKeys: dict[str, list[tuple[int, int, int, int, str]]] = {"nearest": [], "next": []}
    self.orbitalNameMapping = list[str]
    self.spinSymbolsMapping = list[str]
    self.latticeNameMapping = list[str]
    self.subbandNameMapping = list[str]
    self.spinSymbolSingletTripletNameMapping = list[str]
    self.latticeSingletTripletNameMapping = list[str]
    self.maxval = np.float64
    self.efMaxval = np.float64
    self.__initializeSymmetryKeys()
    self.__initializeMapping()
    self.__initializePlotParams()
    logger.info("Initialized GammaAndFillingPlotter")

  """ ---------------------------------------------------------------------------------- """
  """ ---------------------------- Interface methods ----------------------------------- """
  """ ---------------------------------------------------------------------------------- """

  # def getMaxvalSymmetrizedGamma(self):
  #     self.maxval = 0.0
  #     for key in self.symmetryKeys["nearest"]:
  #         for i in range(len(self.symmetryGammaDict[key][:])):
  #             if np.abs(self.symmetryGammaDict[key][i]) > self.maxval:
  #                 self.maxval = np.abs(self.symmetryGammaDict[key][i])
  #                 self.efMaxval = self.params[i][0]

  #     if not self.nNextNeighbors == 0:
  #         for key in self.symmetryKeys["next"]:
  #             for i in range(len(self.nnnSymmetryGammaDict[key][:])):
  #                 if np.abs(self.nnnSymmetryGammaDict[key][i]) > self.maxval:
  #                     self.maxval = np.abs(self.nnnSymmetryGammaDict[key][i])
  #                     self.efMaxval = self.params[i][0]

  #     logger.info(f"Maxval is {self.maxval} at Ef = {self.efMaxval}")

  def plotGammasTwoParam2d(
    self,
    gammasDf: pd.DataFrame,
    chargeDf: pd.DataFrame,
    xKeywords: tuple[str, ...],
    firstXLabel: str = r"$\mu$ (meV)",
    plotSecondX: bool = True,
    secondXLabel: str = r"$n$",
    legendTitle: str = r"$J$ (meV)",
    firstXMax: float = np.inf,
    firstXShift: float = 0,
    yMax: float = np.inf,
    yUnit: str = "(meV)",
    continuousColor: bool = False,
    plotRaw: bool = False,
    yTicks: tuple[str, int] = ("", 0),
    xTicks: tuple[str, int] = ("", 0),
    postfix: str = "",
  ):
    """
    Plots a 2D curve of symmetrized Gammas as a function of argument X,
    where X is the first parameter specified in self.LoadGammas(xKeywords=(X, Y)).
    The second parameter, Y, specifies how many curves, corresponding to different values of Y, are plotted.

    Parameters:
    firstXLabel: str
        Label of the X axis.
    plotSecondX: bool
        If True, a second X axis is plotted.
        It corresponds to carrier concentration and is only sensible for chemical potential/Fermi energy
        being the first argument.
    secondXLabel: str
        Label of the second X axis.
    neighborsToPlot: tuple[str, ...]
        List of neighbors to plot.
        Supported: "nearest", "next".
    legendTitles: tuple[str, ...]
        List of legend titles for nearest/next neighbors. Order must be kept the same as in neighborsToPlot.
        It corresponds to the name of Y parameter.
    firstXMax: float
        Maximum value of the first X axis.
    firstXShift: float
        Shift of the first X axis.
    yMax: float
        Maximum value of the Y axis.
        This is not Y parameter passed to xKeywords.
    yUnit: str
        Unit of the Y axis.
        Supported: '(eV)', '(meV)', '($\\mu$eV) <- Without one backslash'
        This is not Y parameter passed to xKeywords.
    continuousColor: bool
        If True, consecutive curves with different Y values will have a gradually changing color.
        Colorbar will be also plotted.
    plotRaw: bool
        If True, raw gammas (neighbors) are plotted instead of symmetrized ones.
    """
    firstParamKey, secondParamKey = xKeywords
    secondParamValues = gammasDf[secondParamKey].unique()
    self.__setPalette(nColors=len(secondParamValues))

    gammasDf["gammaAbs"] = np.sqrt(gammasDf["gammaRe"] ** 2 + gammasDf["gammaIm"] ** 2)
    gammaAbsMaxval = gammasDf["gammaAbs"].max()

    secondXCallback = None
    neighborGammasList = []
    gammaLabelsCallbacks = []
    gammaNeighorhoodLabels = []

    singlePlotSignatureKey = "i_band" if plotRaw else "symmetry"

    # Pick second axis label
    if plotSecondX:
      if secondXLabel == r"$n$":
        secondXCallback = self.__calculateFillingPerSpinOrbital
      elif secondXLabel == r"$n$ (10\textsuperscript{14} cm\textsuperscript{-2})":
        secondXCallback = self.__calculateFillingPerCm2
      else:
        raise ValueError(f"Unknown secondXLabel: {secondXLabel}")
    else:
      secondXCallback = lambda *args, **kwargs: None

    # Set energy units and multipliers
    yMultiplier = 1
    if yUnit == r"(meV)":
      yMultiplier = 1
    elif yUnit == r"($\mu$eV)":
      yMultiplier = 1e3
    elif yUnit == r"(eV)":
      yMultiplier = 1e-3
    else:
      raise ValueError(f"Unknown yUnit: {yUnit}")

    if continuousColor:
      cmap = plt.cm.inferno
      norm = Normalize(vmin=min(secondParamValues), vmax=max(secondParamValues))

    # Main plotting loop
    for plotSignature in gammasDf[singlePlotSignatureKey].unique():
      fig = plt.figure(figsize=(9, 5), dpi=100)
      # Set up GridSpec (1 row, 1 column, with some spacing)
      if continuousColor:
        gs = gridspec.GridSpec(1, 1, figure=fig, left=0.2, right=0.95, top=0.8, bottom=0.2)
      else:
        gs = gridspec.GridSpec(1, 1, figure=fig, left=0.25, right=0.95, top=0.75, bottom=0.2)
      ax1 = fig.add_subplot(gs[0, 0])

      sortedGammasDf = pd.DataFrame()
      for secondParam in secondParamValues:
        filteredGammasDf = gammasDf[gammasDf[secondParamKey] == secondParam]
        filteredGammasDf = filteredGammasDf[filteredGammasDf[singlePlotSignatureKey] == plotSignature]
        if singlePlotSignatureKey == "i_band":
          filteredGammasDf = filteredGammasDf[filteredGammasDf["i_band"] == filteredGammasDf["j_band"]]
        sortedGammasDf = filteredGammasDf.sort_values(firstParamKey)
        # print(sortedGammasDf)
        if continuousColor:
          color = cmap(norm(secondParam))
          ax1.plot(
            sortedGammasDf[firstParamKey],
            sortedGammasDf["gammaAbs"] * yMultiplier,
            label=secondParam,
            color=color,
            linewidth=2,
          )
        else:
          ax1.plot(sortedGammasDf[firstParamKey], sortedGammasDf["gammaAbs"] * yMultiplier, label=secondParam)

      ax1.set_ylim(
        bottom=0, top=1.02 * gammaAbsMaxval * yMultiplier if yMax == np.inf else yMax
      )  # Guarantee a single scale for all plots
      ax1.set_xlim(left=0, right=firstXMax if firstXMax != np.inf else sortedGammasDf[firstParamKey].max())
      ax1.set_xlabel(firstXLabel)
      ax1.set_ylabel(rf"$|\Gamma_{{{plotSignature}}}|$ {yUnit}")
      # ax1.set_ylabel(
      #     rf"{gammaLabelsCallbacks[nNeighborhood](sublat, symmetry, spin1, spin2)}" + yUnit,
      #     labelpad=20,
      # )
      if yTicks[0] == "linear":
        ax1.yaxis.set_major_locator(ticker.LinearLocator(yTicks[1]))
      elif yTicks == "multiple":
        ax1.yaxis.set_major_locator(ticker.MultipleLocator(yTicks[1]))

      if xTicks[0] == "linear":
        ax1.xaxis.set_major_locator(ticker.LinearLocator(xTicks[1]))
      elif xTicks[0] == "multiple":
        ax1.xaxis.set_major_locator(ticker.MultipleLocator(xTicks[1]))

      # for mu in (31, 79, 141):
      # ax1.scatter(mu, 0.02, marker='v', s=75, color='deeppink', zorder=10, edgecolors='k', linewidth=1)

      ax1.grid(True, linestyle=":")
      if continuousColor:
        sm = ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])  # Required for ScalarMappable
        colorbar = fig.colorbar(sm, ax=ax1)
        colorbar.ax.set_title(r"$J$ (meV)", pad=25)
        # colorbar.set_label(legendTitles[nNeighborhood])  # Update label as needed TODO: this should be variable
        colorbar.set_ticks(np.linspace(min(secondParamValues), max(secondParamValues), 3))
      else:
        # ax1.legend(title=legendTitles[nNeighborhood], loc="best") #TODO: this should be variable
        ax1.legend(title=legendTitle, loc="best")  # TODO: this should be variable

      # Do this as a last step and trigger plt.draw() so that the ticks are already set in their final form
      if plotSecondX:
        plt.draw()
        ax1_ticks = ax1.get_xticks()
        # Plot secondary axis for occupation
        tick_labels = np.interp(ax1_ticks, firstXPlot, secondXPlot)  # Interpolate the mapping
        ax2 = ax1.secondary_xaxis("top")
        ax2.set_xticks(ax1_ticks)  # Use the same positions as `ef_plot`
        ax2.set_xticklabels([f"{val:.1f}" for val in tick_labels])  # Map `n_total_plot` as tick labels
        ax2.set_xlabel(rf"{secondXLabel}", labelpad=16)
        # ax2.set_xlabel(fr"{secondXLabel} (10 \textsuperscript{{-2}})", labelpad=16)
      plt.savefig(f"{self.plotOutputPath}/Gamma2d_{plotSignature}{postfix}.png")
      plt.close()

  def plotGammasThreeParamCmap(
    self,
    firstXLabel: str = r"$\mu$ (meV)",
    plotSecondX: bool = True,
    secondXLabel: str = r"$n$",
    neighborsToPlot: tuple[str, ...] = ("nearest",),
    firstXMax: float = np.inf,
    firstXShift: float = 0,
    yMax: float = np.inf,
    yUnit: str = "(K)",
    colorMax: float = np.inf,
    colorUnit: str = "(meV)",
  ):
    """
    Plots a 2D colormap of symmetrized Gammas as a function of arguments X and Y,
    where X is the first parameter specified in self.LoadGammas(xKeywords=(X, Y, Z))
    and Y is the second one.
    The third parameter, Z, specifies how many maps, corresponding to different values of Z, are plotted.

    Parameters:
    firstXLabel: str
        Label of the X axis.
    plotSecondX: bool
        If True, a second X axis is plotted.
        It corresponds to carrier concentration and is only sensible for chemical potential/Fermi energy
        being the first argument.
    secondXLabel: str
        Label of the second X axis.
    neighborsToPlot: tuple[str, ...]
        List of neighbors to plot.
        Supported: "nearest", "next".
    firstXMax: float
        Maximum value of the first X axis.
    firstXShift: float
        Shift of the first X axis.
    yMax: float
        Maximum value of the Y axis.
        This is not Y parameter passed to xKeywords.
    yUnit: str
        Unit of the Y axis.
        Supported: '(K)', '(mK)'
        This is not Y parameter passed to xKeywords.
    colorMax: float
        Maximum value of the Y axis.
    colorUnit: str
        Unit of the Y axis.
        Supported: '(eV)', '(meV)', '($\\mu$eV) <- Without one backslash'
    """
    X = [element[0] for element in self.params]
    X = sorted(list(set(X)))

    Y = [element[1] for element in self.params]
    Y = sorted(list(set(Y)))

    Z = [element[2] for element in self.params]
    Z = sorted(list(set(Z)))

    gammaZPlot = []
    firstXPlot = []
    secondXPlot = []
    yPlot = []

    secondXCallback = None
    neighborGammasList = []
    neighborKeys = []
    gammaLabelsCallbacks = []
    gammaNeighorhoodLabels = []

    # Assign neighbor gammas
    if "nearest" in neighborsToPlot:
      neighborGammasList.append(self.symmetryGammaDict)
      gammaLabelsCallbacks.append(self.__getNearestNeighborGammaLabel)
      gammaNeighorhoodLabels.append("nearest")
    if "next" in neighborsToPlot:
      neighborGammasList.append(self.nnnSymmetryGammaDict)
      gammaLabelsCallbacks.append(self.__getNextNearestNeighborGammaLabel)
      gammaNeighorhoodLabels.append("next")

    # Pick second axis label
    if plotSecondX:
      if secondXLabel == r"$n$":
        secondXCallback = self.__calculateFillingPerSpinOrbital
      elif secondXLabel == r"$n$ (10\textsuperscript{14} cm\textsuperscript{-2})":
        secondXCallback = self.__calculateFillingPerCm2
      else:
        raise ValueError(f"Unknown secondXLabel: {secondXLabel}")
    else:
      secondXCallback = lambda *args, **kwargs: None

    # Set energy units and multipliers
    if yUnit == r"(K)":
      yMultiplier = 1
    elif yUnit == r"(mK)":
      yMultiplier = 1e3
    else:
      raise ValueError(f"Unknown yUnit: {yUnit}")

    # Set energy units and multipliers
    if colorUnit == r"(meV)":
      colorMultiplier = 1
    elif colorUnit == r"($\mu$eV)":
      colorMultiplier = 1e3
    elif colorUnit == r"(eV)":
      colorMultiplier = 1e-3
    else:
      raise ValueError(f"Unknown yUnit: {yUnit}")

    # Main plotting loop
    for nNeighborhood, gammaDict in enumerate(neighborGammasList):
      for key in self.symmetryKeys[gammaNeighorhoodLabels[nNeighborhood]]:
        for z in Z:
          fig = plt.figure(figsize=(7, 5), dpi=400)
          # Set up GridSpec (1 row, 1 column, with some spacing)
          gs = gridspec.GridSpec(1, 1, figure=fig, left=0.2, right=0.8, top=0.75, bottom=0.25)
          ax1 = fig.add_subplot(gs[0, 0])

          xPlot = []
          xPlotFixedY = []
          secondXPlot = []
          yPlot = []
          gammaColorPlot = []
          for x in X:
            for i in range(len(self.params)):
              if int(self.params[i][2]) == z:
                xPlot.append(self.params[i][0])
                yPlot.append(self.params[i][1] * yMultiplier)
                gammaColorPlot.append(np.abs(gammaDict[key][i]) * colorMultiplier)
              if self.params[i][1] == self.params[0][1]:
                "To get carrier densities only at temperature == 0K"
                xPlotFixedY.append(self.params[i][0] - firstXShift)
                secondXPlot.append(secondXCallback(self.fillingTotal[i]))

          # Creating a grid for colormap
          xUnique = np.unique(xPlot)
          yUnique = np.unique(yPlot)
          xGrid, yGrid = np.meshgrid(xUnique, yUnique)

          points = np.array([xPlot, yPlot]).T
          Gap_grid = griddata(points, gammaColorPlot, (xGrid, yGrid), method="linear", fill_value=0)

          # Plotting a colormap
          colormesh = ax1.pcolormesh(
            xGrid,
            yGrid,
            Gap_grid,
            cmap="inferno",
            norm=PowerNorm(gamma=0.8, vmin=0.0, vmax=colorMax if colorMax != np.inf else max(gammaColorPlot)),
          )

          # Setting labels
          band, spin1, spin2, sublat, symmetry = key
          ax1.set_xlabel(firstXLabel)
          ax1.set_ylabel(rf"T {yUnit}")
          ax1.set_xlim(right=firstXMax if firstXMax != np.inf else max(xPlot))
          ax1.xaxis.set_major_locator(ticker.LinearLocator(5))
          ax1.yaxis.set_major_locator(ticker.LinearLocator(4))

          colorbar = fig.colorbar(colormesh, ax=ax1)
          colorbar.set_label(
            rf"{gammaLabelsCallbacks[nNeighborhood](sublat, symmetry, spin1, spin2)}" + colorUnit,
          )

          # Getting second X axis
          plt.draw()
          ax1_ticks = ax1.get_xticks()
          # Plot secondary axis for occupation
          tick_labels = np.interp(ax1_ticks, xPlotFixedY, secondXPlot)  # Interpolate the mapping
          ax2 = ax1.secondary_xaxis("top")
          ax2.set_xticks(ax1_ticks)  # Use the same positions as `ef_plot`
          ax2.set_xticklabels([f"{val:.1f}" for val in tick_labels])  # Map `n_total_plot` as tick labels
          ax2.set_xlabel(secondXLabel, labelpad=16)

          ax1.tick_params(axis="x", direction="out")
          ax1.tick_params(axis="y", direction="out")
          ax2.tick_params(axis="x", direction="out")

          # Saving figure
          plt.savefig(
            f"../Plots/GammaCmap_{gammaNeighorhoodLabels[nNeighborhood]}_{z}_band{band}_spin{spin1}{spin2}_lat{sublat}_{symmetry}.png"
          )
          plt.close()

  def plotGammasSymmetryFixedKeywords(
    self,
    gammaDf: pd.DataFrame,
    xKeywords: tuple[str, ...],
    xKeywordValues: tuple[float, ...],
    chosenIrrep: str,
    assignBasisMatricesLabels: bool,
  ):

    if not len(xKeywords) == len(xKeywordValues):
      raise Exception("Keyword value has to be specified for each xKeyword")

    filteredGammasDf = gammaDf
    for iKeyword, keyword in enumerate(xKeywords):
      filteredGammasDf = filteredGammasDf[np.isclose(filteredGammasDf[keyword], xKeywordValues[iKeyword])]

    # Choose appropriate symmetry
    filteredGammasDf = filteredGammasDf[filteredGammasDf["symmetry"].str.contains(f"^{chosenIrrep}.*")]

    filteredGammasDf["gammaAbs"] = np.sqrt(filteredGammasDf["gammaRe"] ** 2 + filteredGammasDf["gammaIm"] ** 2)
    filteredGammasDf["gammaPhase"] = np.arctan2(filteredGammasDf["gammaIm"], filteredGammasDf["gammaRe"]) / np.pi

    meV2ueV = 1e3

    fig, ax = plt.subplots(figsize=(14, 4))

    scatter = ax.scatter(
      filteredGammasDf.index,
      filteredGammasDf["gammaAbs"] * meV2ueV,
      c=filteredGammasDf["gammaPhase"],
      cmap="hsv",
      vmin=-1,
      vmax=1,
      s=70,
    )
    cbar = fig.colorbar(scatter, ax=ax, label=r"$\varphi$")
    cbar.set_ticks([-1, -0.5, 0.0, 0.5, 1])

    ax.set_ylabel(r"$|\langle \Gamma^{\xi} | \Delta \rangle|$ ($\mu$eV)")
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False)
    ax.set_xticks(filteredGammasDf.index)
    if assignBasisMatricesLabels:
      ax.set_xticklabels(
        filteredGammasDf["basisMatricesLabel"],
        rotation=-45,
        ha="left",
        rotation_mode="anchor",
        fontsize=15,
      )
    else:
      tickLabelLatex = filteredGammasDf["symmetry"].to_list()
      for i in range(len(tickLabelLatex)):
        tickLabelLatex[i] = rf"${tickLabelLatex[i]}$"
      ax.set_xticklabels(tickLabelLatex)

    ax.yaxis.set_major_locator(ticker.LinearLocator(4))
    plt.show()

  # TODO: genralize this to arbitrary critiacl parameter i.e. Temperature, field etc.
  def plotCriticalTemperatures(
    self,
    firstXLabel: str = r"$\mu$ (meV)",
    plotSecondX: bool = True,
    secondXLabel: str = r"$n$",
    neighborsToPlot: tuple[str, ...] = ("nearest",),
    firstXMax: float = np.inf,
    firstXShift: float = 0,
    yMax: float = np.inf,
    yUnit: str = "(K)",
    criticalThreshold: float = 5e-2,
  ):
    """
    Plots a 2D graphs of critical temperatures for given symmetrized Gammas as a function of argument X,
    where X is the first parameter specified in self.LoadGammas(xKeywords=(X, Y, Z))
    and Y is the second one.
    The third parameter, Z, specifies how many curves, corresponding to different values of Z, are plotted.

    Parameters:
    firstXLabel: str
        Label of the X axis.
    plotSecondX: bool
        If True, a second X axis is plotted.
        It corresponds to carrier concentration and is only sensible for chemical potential/Fermi energy
        being the first argument.
    secondXLabel: str
        Label of the second X axis.
    neighborsToPlot: tuple[str, ...]
        List of neighbors to plot.
        Supported: "nearest", "next".
    firstXMax: float
        Maximum value of the first X axis.
    firstXShift: float
        Shift of the first X axis.
    yMax: float
        Maximum value of the Y axis.
        This is not Y parameter passed to xKeywords.
    yUnit: str
        Unit of the Y axis.
        Supported: '(K)', '(mK)'
        This is not Y parameter passed to xKeywords.
    criticalThreshold: float
        Threshold for critical temperatures.
        Fraction gamma(T)/Gamma(0) below which we consider gamma to be "zero".
    """
    X = [element[0] for element in self.params]
    X = sorted(list(set(X)))

    Y = [element[1] for element in self.params]
    Y = sorted(list(set(Y)))

    Z = [element[2] for element in self.params]
    Z = sorted(list(set(Z)))

    secondXPlot = []
    yPlot = []

    secondXCallback = None
    neighborGammasList = []
    neighborKeys = []
    gammaLabelsCallbacks = []
    gammaNeighorhoodLabels = []

    # Assign neighbor gammas
    if "nearest" in neighborsToPlot:
      neighborGammasList.append(self.symmetryGammaDict)
      gammaLabelsCallbacks.append(self.__getNearestNeighborGammaLabel)
      gammaNeighorhoodLabels.append("nearest")
    if "next" in neighborsToPlot:
      neighborGammasList.append(self.nnnSymmetryGammaDict)
      gammaLabelsCallbacks.append(self.__getNextNearestNeighborGammaLabel)
      gammaNeighorhoodLabels.append("next")

    # Pick second axis label
    if plotSecondX:
      if secondXLabel == r"$n$":
        secondXCallback = self.__calculateFillingPerSpinOrbital
      elif secondXLabel == r"$n$ (10\textsuperscript{14} cm\textsuperscript{-2})":
        secondXCallback = self.__calculateFillingPerCm2
      else:
        raise ValueError(f"Unknown secondXLabel: {secondXLabel}")
    else:
      secondXCallback = lambda *args, **kwargs: None

    # Set energy units and multipliers
    if yUnit == r"(K)":
      yMultiplier = 1
    elif yUnit == r"(mK)":
      yMultiplier = 1e3
    else:
      raise ValueError(f"Unknown yUnit: {yUnit}")

    # Main plotting loop
    for nNeighborhood, gammaDict in enumerate(neighborGammasList):
      for key in self.symmetryKeys[gammaNeighorhoodLabels[nNeighborhood]]:
        fig = plt.figure(figsize=(7, 5), dpi=400)
        # Set up GridSpec (1 row, 1 column, with some spacing)
        gs = gridspec.GridSpec(1, 1, figure=fig, left=0.18, right=0.9, top=0.85, bottom=0.25)
        ax1 = fig.add_subplot(gs[0, 0])

        secondXPlot = []
        xPlotFixed = []
        for z in Z:
          gammaZero = {}
          # Finding zero-temperature values
          for i in range(len(self.params)):
            if int(self.params[i][2]) == z and self.params[i][1] == Y[0]:
              gammaZero[self.params[i][0]] = np.abs(gammaDict[key][i])
              if z == Z[0]:
                secondXPlot.append(secondXCallback(self.fillingTotal[i]))
                xPlotFixed.append(self.params[i][0])

          # Keeping all values above threshold
          tCriticalDict = {}
          for i in range(len(self.params)):
            if int(self.params[i][2]) == z:
              xVal = self.params[i][0]
              zeroTempVal = gammaZero[xVal]
              currentVal = np.abs(gammaDict[key][i])
              if currentVal / zeroTempVal < criticalThreshold:
                temperature = self.params[i][1] * yMultiplier
                if xVal not in list(tCriticalDict.keys()):
                  tCriticalDict[xVal] = temperature
                else:
                  tCriticalDict[xVal] = min(tCriticalDict[xVal], temperature)

          xPlot = list(tCriticalDict.keys())
          yPlot = list(tCriticalDict.values())
          ax1.scatter(xPlot, yPlot, marker="o", c="blue", s=100)

        # Setting labels
        band, spin1, spin2, sublat, symmetry = key
        ax1.grid(True, linestyle=":")
        ax1.set_xlabel(firstXLabel)
        ax1.set_ylabel(rf"$T_c$ {yUnit}")
        ax1.set_xlim(right=firstXMax if firstXMax != np.inf else max(xPlotFixed))
        ax1.set_ylim(bottom=0)
        if yMax != np.inf:
          ax1.set_ylim(top=yMax)
        ax1.xaxis.set_major_locator(ticker.LinearLocator(4))
        ax1.yaxis.set_major_locator(ticker.LinearLocator(5))
        ax1.tick_params(axis="both", which="major", pad=10)

        ax1.annotate(
          "",
          xy=(21.0, 130),
          xytext=(21.0, 180),
          arrowprops=dict(
            arrowstyle="-|>",  # or '-|>', '<->', etc.
            color="blue",
            lw=2,
          ),
        )

        # Bottom X axis being electron concentration
        plt.draw()
        ax1_ticks = ax1.get_xticks()
        # Plot secondary axis for occupation

        tick_labels = np.interp(ax1_ticks, xPlotFixed, secondXPlot)  # Interpolate the mapping
        tick_labels = [tick * 10 for tick in tick_labels]
        ax1.set_xticklabels([f"{val:.1f}" for val in tick_labels])  # Map `n_total_plot` as tick labels
        ax1.set_xlabel(r"$n$ (10\textsuperscript{13} cm\textsuperscript{-2})", labelpad=10)

        ax1.tick_params(axis="x", direction="in")
        ax1.tick_params(axis="y", direction="in")

        # Saving figure
        plt.savefig(
          f"../Plots/CriticalTemperature_{gammaNeighorhoodLabels[nNeighborhood]}_band{band}_spin{spin1}{spin2}_lat{sublat}_{symmetry}.png"
        )
        plt.close()

  def plotFillingFermi(self):
    secondParamValues = [element[1] for element in self.params]
    secondParamValues = sorted(list(set(secondParamValues)))
    self.__setPalette(nColors=len(set(secondParamValues)))

    fig = plt.figure(figsize=(7, 5), dpi=400)
    # Set up GridSpec (1 row, 1 column, with some spacing)
    gs = gridspec.GridSpec(1, 1, figure=fig, left=0.2, right=0.8, top=0.75, bottom=0.2)
    ax1 = fig.add_subplot(gs[0, 0])
    ef_plot = []
    n_total_plot = []
    n_total_centimeters = []

    for secondParam in secondParamValues:
      ef_plot = []
      n_total_plot = []

      for i in range(len(self.params)):
        if int(self.params[i][1]) == int(secondParam):
          n_total_plot.append(self.fillingTotal[i] / 12.0 * 100)
          ef_plot.append(self.params[i][0] - self.eMinimal)
      ax1.plot(
        ef_plot,
        n_total_plot,
        "-",
        label=format(secondParam, ".1f"),
      )

    ax1.legend(title=r"$U$ (meV)", loc="best")
    ax1.set_xlabel(r"$\mu$ (meV)")
    ax1.set_ylabel(r"$n$ (10 \textsuperscript{-2})", labelpad=10)
    ax1.set_xlim(right=150)
    ax1.set_ylim(top=16)
    ax1.xaxis.set_major_locator(ticker.MultipleLocator(30))
    ax1.yaxis.set_major_locator(ticker.MultipleLocator(5))
    ax1.grid(True, linestyle=":")
    plt.draw()

    ax1_ticks = ax1.get_yticks()
    tick_labels = []
    for tick in ax1_ticks:
      tick_labels.append(self.__calculateFillingPerCm2(tick / 100 * 12))
    # Plot secondary axis for occupation
    # ax2 = ax1.secondary_yaxis("right")
    # ax2.set_yticks(ax1_ticks)  # Use the same positions as `ef_plot`
    # ax2.set_yticklabels([f"{val:.1f}" for val in tick_labels])  # Map `n_total_plot` as tick labels
    # ax2.set_ylabel(r"$n$ (10 \textsuperscript{-14} cm\textsuperscript{-2})", labelpad=45, rotation=270)  # Customize units as needed

    plt.savefig("../Plots/FillingFermiTotal.png")
    plt.close()

  def plotGammaRealSpace(
    self, gammaDf: pd.DataFrame, postfix: str = "", selectedBands: list[tuple[int, int, int]] | None = None
  ) -> None:
    # Generate neighbor position vectors
    sqrt3 = np.sqrt(3.0)
    sqrt3_2 = sqrt3 / 2.0

    neighbor_vectors = np.array([
      # 0-th (on-site)
      [0, 0],
      # 1-st neighbors (A -> B, then B -> A)
      [0, 1],
      [-sqrt3_2, -0.5],
      [sqrt3_2, -0.5],
      [0, -1],
      [sqrt3_2, 0.5],
      [-sqrt3_2, 0.5],
      # 2-nd neighbors (same sublattice)
      [sqrt3, 0],
      [sqrt3_2, 1.5],
      [-sqrt3_2, 1.5],
      [-sqrt3, 0],
      [-sqrt3_2, -1.5],
      [sqrt3_2, -1.5],
      # # 3-rd neighbors (A -> B, then B -> A)
      # [0, 2],
      # [-sqrt3, -1],
      # [sqrt3, -1],
      # [0, -2],
      # [sqrt3, 1],
      # [-sqrt3, 1],
      # # 4-th neighbors (same sublattice)
      # [2 * sqrt3, 0],
      # [sqrt3, 3],
      # [-sqrt3, 3],
      # [-2 * sqrt3, 0],
      # [-sqrt3, -3],
      # [sqrt3, -3],
      # # 5-th neighbors (A -> B, then B -> A)
      # [sqrt3_2, 2.5],
      # [-sqrt3_2, 2.5],
      # [-2 * sqrt3_2, -0.5],
      # [-sqrt3_2, -2.5],
      # [sqrt3_2, -2.5],
      # [2 * sqrt3_2, 0.5],
      # [-sqrt3_2, -2.5],
      # [sqrt3_2, -2.5],
      # [2 * sqrt3_2, 0.5],
      # [sqrt3_2, 2.5],
      # [-sqrt3_2, 2.5],
      # [-2 * sqrt3_2, -0.5],
      # # 6-th neighbors (same sublattice)
      # [0, 3],
      # [-3 * sqrt3_2, 1.5],
      # [3 * sqrt3_2, 1.5],
      # [0, -3],
      # [3 * sqrt3_2, -1.5],
      # [-3 * sqrt3_2, -1.5],
    ])

    # Colormaps
    cmap_amp = plt.cm.viridis
    cmap_phase = plt.cm.hsv
    cmap_reim = plt.cm.RdBu_r

    if selectedBands is None:
      selectedBands = list(
        itertools.product(
          gammaDf["band"].unique(),
          gammaDf["i_band"].unique(),
          gammaDf["j_band"].unique(),
        )
      )

    for band, iBand, jBand in selectedBands:
      fig, axes = plt.subplots(2, 2, figsize=(12, 10), sharex=True, sharey=True, constrained_layout=False)

      gammaFiltered = gammaDf.loc[
        (gammaDf["band"] == band) & (gammaDf["i_band"] == iBand) & (gammaDf["j_band"] == jBand),
        ["neighbor", "gammaRe", "gammaIm"],
      ].reset_index(drop=True)

      gammaFiltered["amplitude"] = np.sqrt(gammaFiltered["gammaRe"] ** 2 + gammaFiltered["gammaIm"] ** 2)
      gammaFiltered["phase"] = np.arctan2(gammaFiltered["gammaIm"], gammaFiltered["gammaRe"]) / np.pi

      # Normalizations
      norm_amp = plt.Normalize(vmin=gammaFiltered["amplitude"].min(), vmax=gammaFiltered["amplitude"].max())
      norm_phase = plt.Normalize(vmin=-1.0, vmax=1.0)
      max_reim = np.max(np.abs(np.concatenate([gammaFiltered["gammaRe"], gammaFiltered["gammaIm"]])))
      norm_reim = plt.Normalize(vmin=-max_reim, vmax=max_reim)

      def draw(ax, values, cmap, norm, title):
        for i, neighbor in enumerate(neighbor_vectors):
          if self.__isValidNeighbor(iBand, jBand, i):
            color = cmap(norm(values[i]))
            ax.arrow(0, 0, neighbor[0], neighbor[1], head_width=0.15, head_length=0.1, fc=color, ec=color, linewidth=2)
            ax.scatter(neighbor[0], neighbor[1], c=[color], s=200, zorder=5)
        ax.set_aspect("equal")
        ax.grid(True, alpha=0.3)
        ax.set_title(title, fontsize=12, pad=8)
        ax.tick_params(labelsize=9)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        plt.colorbar(sm, ax=ax, shrink=0.9)

      draw(axes[0, 0], gammaFiltered["amplitude"], cmap_amp, norm_amp, rf"$|\Delta_{{{iBand}{jBand}}}|$")
      draw(axes[0, 1], gammaFiltered["phase"], cmap_phase, norm_phase, rf"$\arg(\Delta_{{{iBand}{jBand}}})/\pi$")
      draw(axes[1, 0], gammaFiltered["gammaRe"], cmap_reim, norm_reim, rf"$\Re(\Delta_{{{iBand}{jBand}}})$")
      draw(axes[1, 1], gammaFiltered["gammaIm"], cmap_reim, norm_reim, rf"$\Im(\Delta_{{{iBand}{jBand}}})$")

      filename = os.path.join(self.plotOutputPath, f"DeltaRealSpace_i{iBand}_j{jBand}_band{band}_{postfix}.png")
      fig.savefig(filename, bbox_inches="tight")
      plt.close()
      logger.info(f"Plotted DeltaRealSpace for i_band = {iBand}, j_band = {jBand} band = {band}")

  def __isValidNeighbor(self, i_band: int, j_band: int, neighbor: int) -> bool:
    """
    Return true if given neighbor should be taken into consideration for a given matrix element.
    NOTICE: it only works for two sublattices for now.
    """
    nOrbitals = 3
    i_sublat = ((i_band - 1) // nOrbitals) % self.nSublats
    j_sublat = ((j_band - 1) // nOrbitals) % self.nSublats
    # TODO: Store those arrays in a different function/constructor or something.
    intralat_indices = np.array([
      0,  # on-site
      7,
      8,
      9,
      10,
      11,
      12,  # 2nd neighbors
      19,
      20,
      21,
      22,
      23,
      24,  # 4th neighbors
      37,
      38,
      39,
      40,
      41,
      42,  # 6th neighbors
    ])
    inter_ab_indices = np.array([
      1,
      2,
      3,  # 1st neighbors
      13,
      14,
      15,  # 3rd neighbors
      25,
      26,
      27,
      28,
      29,
      30,  # 5th neighbors
    ])
    inter_ba_indices = np.array([
      4,
      5,
      6,  # 1st neighbors
      16,
      17,
      18,  # 3rd neighbors
      31,
      32,
      33,
      34,
      35,
      36,  # 5th neighbors
    ])

    if i_sublat == j_sublat:
      if neighbor in intralat_indices:
        return True
      else:
        return False
    else:
      if neighbor not in intralat_indices:
        if i_sublat == 0 and j_sublat == 1 and neighbor in inter_ab_indices:
          return True
        if i_sublat == 1 and j_sublat == 0 and neighbor in inter_ba_indices:
          return True
        else:
          return False
      else:
        return False

  """ ---------------------------------------------------------------------------------- """
  """ ---------------------------- Private methods ------------------------------------- """
  """ ---------------------------------------------------------------------------------- """

  def __initializeSymmetryKeys(self):
    pass
    # # Nearest neighbors
    # for band in range(1, max(1, self.subbands) + 1):
    #     for spin1 in range(1, 3):
    #         for spin2 in range(1, 3):
    #             for sublat in range(1, self.layerCouplings + 1):
    #                 for symmetry in self.projector.getSymmetryNames():
    #                     self.symmetryKeys["nearest"].append(
    #                         (band, spin1, spin2, sublat, symmetry)
    #                     )

    # # Next-to-nearest neighbors
    # for band in range(1, max(1, self.subbands) + 1):
    #     for spin1 in range(1, 3):
    #         for spin2 in range(1, 3):
    #             for sublat in range(1, self.sublattices + 1):
    #                 for symmetry in self.projector.getSymmetryNames():
    #                     self.symmetryKeys["next"].append(
    #                         (band, spin1, spin2, sublat, symmetry)
    #                     )

  def __initializeMapping(self):
    pass
    # self.orbitalNameMapping = ["yz", "zx", "xy"]
    # self.spinSymbolsMapping = [r"\uparrow", r"\downarrow"]
    # self.spinSymbolSingletTripletNameMapping = [
    #     r"S",
    #     r"T",
    # ]
    # self.latticeNameMapping = [rf"Ti_{i}" for i in range(1, self.sublattices + 1)]
    # self.subbandNameMapping = [rf"n_{i}" for i in range(1, self.subbands + 1)]

  def __initializePlotParams(self):
    plt.rcParams["text.usetex"] = True
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = "Computer Modern Roman"
    plt.rcParams["font.sans-serif"] = "Computer Modern Sans serif"
    plt.rcParams["font.monospace"] = "Computer Modern Typewriter"
    plt.rcParams["axes.titlesize"] = 36
    plt.rcParams["axes.labelsize"] = 36
    plt.rcParams["xtick.labelsize"] = 30
    plt.rcParams["ytick.labelsize"] = 30
    plt.rcParams["legend.fontsize"] = 20
    plt.rcParams["legend.title_fontsize"] = 24
    # Optionally, add custom LaTeX preamble
    plt.rcParams["text.latex.preamble"] = r"\usepackage{amsmath} \usepackage{amsfonts} \usepackage{amssymb}"

    self.__setPalette()

    # Set rcParams for tighter layout
    plt.rcParams["figure.autolayout"] = False
    plt.rcParams["figure.constrained_layout.use"] = False
    plt.rcParams["axes.linewidth"] = 1.2

    # Set rcParams to show ticks on both left and right sides
    plt.rcParams["xtick.direction"] = "in"
    plt.rcParams["ytick.direction"] = "in"
    plt.rcParams["xtick.bottom"] = True
    plt.rcParams["ytick.left"] = True
    plt.rcParams["xtick.top"] = True
    plt.rcParams["ytick.right"] = True

    plt.rcParams["axes.xmargin"] = 0.01

  def __setPalette(self, nColors: int = 3, palette: str = "contrast5"):
    # Define available custom palettes
    custom_palettes = {
      "contrast5": ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"],
      "contrast10": [
        "#1f77b4",
        "#ff7f0e",
        "#2ca02c",
        "#d62728",
        "#9467bd",
        "#8c564b",
        "#e377c2",
        "#7f7f7f",
        "#bcbd22",
        "#17becf",
      ],
      "contrastScientific9": [
        "#E69F00",
        "#56B4E9",
        "#009E73",
        "#F0E442",
        "#0072B2",
        "#D55E00",
        "#CC79A7",
        "#999999",
        "#000000",
        "#FFFFFF",
      ],
      "brb3": ["#000000", "#000000", "#E4000F", "#E4000F", "#013FF9"],
    }

    if palette in custom_palettes:
      base_palette = custom_palettes[palette]
      # Repeat colors if nColors > palette length
      self.palette = [base_palette[i % len(base_palette)] for i in range(nColors)]
    else:
      # Use seaborn palette
      self.palette = sns.color_palette(palette, nColors)

    # Set the color cycle
    plt.rcParams["axes.prop_cycle"] = plt.cycler(color=self.palette)

  def __getNearestNeighborGammaLabel(self, sublat: int, symmetry: str, spin1: int, spin2: int) -> str:
    return rf"$\Gamma_{{\alpha \overline{{\alpha}}}}^{{{symmetry}}}$"

  def __getNextNearestNeighborGammaLabel(self, sublat: int, symmetry: str, spin1: int, spin2: int) -> str:
    return rf"$\Gamma_{{\alpha \alpha}}^{{{symmetry}}}$"

  def __getMaterialsLatticeConstant(self, material: str) -> float:
    """Calculates lattice constant of hexagonal lattice for a given material."""
    if material == "KTO":
      return np.sqrt(2.0 / 3.0) * 3.988  # angstroms
    elif material == "STO":
      return np.sqrt(2.0 / 3.0) * 3.905  # angstroms
    else:
      raise ValueError("Unknown material")

  def __calculateFillingPerCm2(self, filling: float) -> float:
    """Calculates electronic filling in 10^14 cm^-2"""
    return filling / (3 * np.sqrt(3.0) / 2.0 * (self.a_tilde * 1e-8) ** 2) / 1e14

  def __calculateFillingPerSpinOrbital(self, filling: float) -> float:
    return filling / 12

  def __detectOutliers(self, x, y):
    """This method detects too steep gradients for a given curve and classify them as outliers"""
    dy_dx = np.gradient(y, x)
    threshold = 2 * np.std(dy_dx)
    outliers = np.abs(dy_dx) > threshold
    x_out = [x[i] for i in range(len(x)) if outliers[i]]
    y_out = [y[i] for i in range(len(y)) if outliers[i]]
    return x_out, y_out

  """ ---------------------------------------------------------------------------------- """
  """ ---------------------------- Special methods ------------------------------------- """
  """ ---------------------------------------------------------------------------------- """
