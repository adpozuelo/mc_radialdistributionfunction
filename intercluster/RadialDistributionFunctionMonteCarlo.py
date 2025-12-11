from RadialDistributionFunction import RadialDistributionFunction
from random import random
from math import exp
import configparser as conf
import numpy as np
from lammps import lammps
import ctypes as ct
import time
import os
import math


class RadialDistributionFunctionMonteCarlo(RadialDistributionFunction):
    # def __init__(self):
    #     print("----------------------------------")
    #     print("-- Radial Distribution Function Monte Carlo --")
    #     print("----------------------------------")

    def loadConfigFile(self, inputConfFile="rdfmc_input.conf"):
        # print("* Loading input config file")
        time_super = super().loadConfigFile(inputConfFile)
        time_start = time.time()
        self._maxIter = int(self._config["mc"]["maxIter"])
        self._msePrecission = float(self._config["mc"]["msePrecission"])
        self._kt = float(self._config["mc"]["kt"])
        self._deltaDensityPerCluster = float(
            self._config["mc"]["deltaDensityPerCluster"]
        )
        self._minDensityPerCluster = float(self._config["mc"]["minDensityPerCluster"])
        self._maxDensityPerCluster = float(self._config["mc"]["maxDensityPerCluster"])
        self._midrangeDensityPerCluster = (
            self._maxDensityPerCluster + self._minDensityPerCluster
        ) / 2.0
        self._deltaRadiusPerCluster = float(self._config["mc"]["deltaRadiusPerCluster"])
        self._minRadiusPerCluster = float(self._config["mc"]["minRadiusPerCluster"])
        self._maxRadiusPerCluster = float(self._config["mc"]["maxRadiusPerCluster"])
        self._midrangeRadiusPerCluster = (
            self._maxRadiusPerCluster + self._minRadiusPerCluster
        ) / 2.0
        self._rdfRefFile = str(self._config["mc"]["rdfRefFile"])
        self._outputMseFile = str(self._config["output"]["outputMseFile"])
        time_stop = time.time()
        # print("* Input config file loaded")
        return time_stop - time_start + time_super

    def initVariables(self):
        # print("* Initializing SF variables")
        time_super = super().initVariables()
        time_start = time.time()
        self._rdfref = np.loadtxt(self._rdfRefFile, dtype=np.float64)
        self._rdfref = self._rdfref[:, 1]
        time_stop = time.time()
        # print("* SF variables initialized")
        return time_stop - time_start + time_super

    def runMonteCarlo(self):
        # print("* Monte Carlo runnning")
        time_super = self.runRadialDistributionFunction()
        time_start = time.time()
        nBinsMSE = len(self._rdfref)
        mseMin = self._mse = np.sqrt(
            np.sum(np.square(np.subtract(self._rdfref, self._gdr[:nBinsMSE])))
        )
        nAccept = mcIter = 0
        with open(self._outputMseFile, "w", buffering=1) as file:
            file.write(f"# nAcc MeanSquareError Dens_PC Rad_PC\n")
            file.write(
                (
                    f"{nAccept:6d} {self._mse:.9e} {self._densityPerCluster:.5f} "
                    f"{self._radiusPerCluster:.3f}\n"
                )
            )
            print(f"# Step rAcc MeanSquareError Dens_PC Rad_PC < B")
            print(
                (
                    f"{mcIter:6d} {0.0:.2f} {self._mse:.9e} {self._densityPerCluster:.5f} "
                    f"{self._radiusPerCluster:.3f} {0:d} {0:d}"
                )
            )
            while mcIter < self._maxIter:
                mcIter += 1
                densityPerClusterTmp = (
                    self._densityPerCluster
                    + self._deltaDensityPerCluster * (2 * random() - 1)
                )
                if (
                    densityPerClusterTmp < self._minDensityPerCluster
                    or densityPerClusterTmp > self._maxDensityPerCluster
                ):
                    densityPerClusterTmp = self._midrangeDensityPerCluster
                radiusPerClusterTmp = (
                    self._radiusPerCluster
                    + self._deltaRadiusPerCluster * (2 * random() - 1)
                )
                if (
                    radiusPerClusterTmp < self._minRadiusPerCluster
                    or radiusPerClusterTmp > self._maxRadiusPerCluster
                ):
                    radiusPerClusterTmp = self._midrangeRadiusPerCluster
                self._nAtomsPerCluster = self._densityPerCluster * (
                    4 * math.pi * self._radiusPerCluster**3 / 3
                )
                self._clusterMass = self._nAtomsPerCluster * self._massPerAtom
                self.writePotTable(radiusPerClusterTmp, densityPerClusterTmp)
                self._lmp.command(f"mass 1 {self._clusterMass}")
                self._lmp.command(f"pair_coeff 1 1 pot.dat SARLI 92.99")
                self._lmp.command("run 50000")
                time_stop = time.time()
                time_super += time_stop - time_start
                time_super += self.runRadialDistributionFunction()
                time_start = time.time()
                mseTmp = np.sqrt(
                    np.sum(np.square(np.subtract(self._rdfref, self._gdr[:nBinsMSE])))
                )
                bolzPass = 0
                msePass = mseTmp < self._mse
                if msePass:
                    nAccept += 1
                    self._densityPerCluster = densityPerClusterTmp
                    self._radiusPerCluster = radiusPerClusterTmp
                    self._mse = mseTmp
                else:
                    diff_mse_kt = (mseTmp - self._mse) / self._kt
                    bolzPass = exp(-diff_mse_kt) > random()
                    if bolzPass:
                        nAccept += 1
                        self._densityPerCluster = densityPerClusterTmp
                        self._radiusPerCluster = radiusPerClusterTmp
                        self._mse = mseTmp
                if self._mse < mseMin:
                    mseMin = self._mse
                    self.writeOutput(mcIter)
                rAccept = nAccept / mcIter
                if msePass or bolzPass:
                    file.write(
                        (
                            f"{nAccept:6d} {self._mse:.9e} {self._densityPerCluster:.5f} "
                            f"{self._radiusPerCluster:.3f}\n"
                        )
                    )
                print(
                    (
                        f"{mcIter:6d} {rAccept:.2f} {self._mse:.9e} {self._densityPerCluster:.5f} "
                        f"{self._radiusPerCluster:.3f} {msePass:d} {bolzPass:d}"
                    )
                )
                if self._mse < self._msePrecission:
                    print(f"MeanSquareError precission's limit reached!")
                    break
        time_stop = time.time()
        # print("* Monte Carlo finished")
        return time_stop - time_start + time_super

    def writeOutput(self, step):
        # print("* Writing output file")
        time_start = time.time()
        nBindsDiv2 = round(self._nBins / 2.0)
        self._gdr = np.vstack((self._rX[:nBindsDiv2], self._gdr[:nBindsDiv2])).T
        np.savetxt(
            self._ouputFile,
            self._gdr,
            header=(
                f"# step={step} mse={self._mse} DensityPerCluster={self._densityPerCluster} "
                f"RadiusPerCluster={self._radiusPerCluster} massPerCluster={self._clusterMass}\n"
            ),
        )
        time_stop = time.time()
        # print("* Output file writed")
        return time_stop - time_start
