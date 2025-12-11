import configparser as conf
import numpy as np
from lammps import lammps
import ctypes as ct
import _ctypes as _ct
import time
import math


class RadialDistributionFunction:
    def loadConfigFile(self, inputConfFile="rdf_input.conf"):
        # print("* Loading input config file")
        time_start = time.time()
        self._config = conf.ConfigParser()
        self._config.read(inputConfFile)
        self._deltar = float(self._config["rdf"]["deltar"])
        self._nIterAverage = int(self._config["rdf"]["nIterAverage"])
        self._densityPerCluster = float(self._config["system"]["densityPerCluster"])
        self._radiusPerCluster = float(self._config["system"]["radiusPerCluster"])
        self._massPerAtom = float(self._config["system"]["massPerAtom"])
        self._speciesChars = np.array(
            self._config["species"]["speciesChars"].split(" "), dtype=str
        )
        self._nCudaThreads = int(self._config["cuda"]["nCudaThreads"])
        self._initLammpsFile = str(self._config["lammps"]["initLammpsFile"])
        self._ouputFile = str(self._config["output"]["ouputFile"])
        time_stop = time.time()
        # print("* Input self._config file loaded")
        return time_stop - time_start

    def writePotTable(self, radius, density):
        time_start = time.time()
        self._intPot = ct.CDLL("intpot.so")
        self._intPot.write_pot.argtypes = [
            ct.c_double,
            ct.c_double,
        ]
        self._intPot.write_pot(
            ct.c_double(radius),
            ct.c_double(density),
        )
        time_stop = time.time()
        return time_stop - time_start

    def initLammps(self):
        # print("* Initializing LAMMPS")
        time_start = time.time()
        self._lmp = lammps(cmdargs=["-sf", "gpu", "-nocite", "-screen", "none"])
        # self._lmp = lammps(cmdargs=["-sf", "gpu"])
        self._lmp.command("include " + self._initLammpsFile)
        time_stop = time.time()
        # print("* LAMMPS Initialized")
        return time_stop - time_start

    def initVariables(self):
        # print("* Initializing RDF variables")
        time_start = time.time()
        self._side = np.array(self._lmp.extract_box()[1], dtype=np.float32)
        self._lammpsExtractAtoms()
        self._nDim, self._nMol = self._rXYZ.shape
        self._density = self._nMol / np.prod(self._side)
        self._nAtomsPerCluster = self._densityPerCluster * (
            4 * math.pi * self._radiusPerCluster**3 / 3
        )
        self._clusterMass = self._nAtomsPerCluster * self._massPerAtom
        self._sideMin = np.min(self._side)
        self._sideMinDiv2Power2 = (self._sideMin / 2.0) ** 2
        self._nBins = round(self._sideMin / self._deltar)
        self._rX = np.linspace(0, self._sideMin, self._nBins)
        self._gdr = np.zeros(self._nBins, dtype=np.float32)
        self._timeFortran = np.array(0.0, dtype=np.float32)
        self._gdrPtr = self._gdr.ctypes.data_as(ct.POINTER(ct.c_float))
        self._sidePtr = self._side.ctypes.data_as(ct.POINTER(ct.c_float))
        self._timeFortranPtr = self._timeFortran.ctypes.data_as(ct.POINTER(ct.c_float))
        time_stop = time.time()
        # print("* RDF variables initialized")
        return time_stop - time_start

    def initRadialDistributionFunction(self):
        # print("* Initializing RadialDistributionFunction")
        time_start = time.time()
        self._rdfCudaLib = ct.CDLL("rdfGpuLib.so").rdf
        self._rdfCudaLib.argtypes = [
            ct.POINTER(ct.c_float),  # timeFortranPtr (inout)
            ct.POINTER(ct.c_float),  # gdrPtr (inout)
            ct.POINTER(ct.c_float),  # atomsXYZPtr (in)
            ct.POINTER(ct.c_float),  # side (in)
            ct.c_int,  # iter (in)
            ct.c_int,  # nIter (in)
            ct.c_int,  # nMol (in)
            ct.c_int,  # nDim (in)
            ct.c_int,  # nBins (in)
            ct.c_float,  # sideMinDiv2Power2 (in)
            ct.c_float,  # deltar (in)
        ]
        time_stop = time.time()
        time_elapsed = time_stop - time_start
        self._rdfCudaLib(
            self._timeFortranPtr,
            self._gdrPtr,
            self._rXYZPtr,
            self._sidePtr,
            ct.c_int(0),
            ct.c_int(self._nIterAverage),
            ct.c_int(self._nMol),
            ct.c_int(self._nDim),
            ct.c_int(self._nBins),
            ct.c_float(self._sideMinDiv2Power2),
            ct.c_float(self._deltar),
        )
        # print("* RadialDistributionFunction initialized")
        return time_elapsed + self._timeFortran

    def runRadialDistributionFunction(self):
        # print("* Radial Distribution Function runnning")
        time_elapsed = 0.0
        time_start = time.time()
        self._lammpsExtractAtoms()
        self._gdr = np.zeros(self._nBins, dtype=np.float32)
        self._gdrPtr = self._gdr.ctypes.data_as(ct.POINTER(ct.c_float))
        time_stop = time.time()
        time_elapsed += time_stop - time_start
        for iter in range(1, self._nIterAverage + 1):
            self._rdfCudaLib(
                self._timeFortranPtr,
                self._gdrPtr,
                self._rXYZPtr,
                self._sidePtr,
                ct.c_int(iter),
                ct.c_int(self._nIterAverage),
                ct.c_int(self._nMol),
                ct.c_int(self._nDim),
                ct.c_int(self._nBins),
                ct.c_float(self._sideMinDiv2Power2),
                ct.c_float(self._deltar),
            )
            time_elapsed += self._timeFortran
            time_start = time.time()
            self._lmp.command("run 1000")
            self._lammpsExtractAtoms()
            time_stop = time.time()
            time_elapsed += time_stop - time_start
        time_start = time.time()
        for i in range(self._nBins):
            ri = self._rX[i]
            deltaV = (
                4
                * math.pi
                * ((ri + self._deltar / 2.0) ** 3 - (ri - self._deltar / 2.0) ** 3)
                / 3.0
            )
            const = 2.0 / (deltaV * self._nMol * self._density)
            self._gdr[i] *= const
        time_stop = time.time()
        time_elapsed += time_stop - time_start
        # print("* Radial Distribution Function finished")
        return time_elapsed

    def cleanRadialDistributionFunction(self):
        # print("* Cleaning Structure Factor")
        self._rdfCudaLib(
            self._timeFortranPtr,
            self._gdrPtr,
            self._rXYZPtr,
            self._sidePtr,
            ct.c_int(-1),
            ct.c_int(self._nIterAverage),
            ct.c_int(self._nMol),
            ct.c_int(self._nDim),
            ct.c_int(self._nBins),
            ct.c_float(self._sideMinDiv2Power2),
            ct.c_float(self._deltar),
        )
        # print("* Structure Factor cleaned")
        return self._timeFortran

    def writeOutput(self):
        # print("* Writing output file")
        time_start = time.time()
        nBindsDiv2 = round(self._nBins / 2.0)
        self._gdr = np.vstack((self._rX[:nBindsDiv2], self._gdr[:nBindsDiv2])).T
        np.savetxt(self._ouputFile, self._gdr)
        time_stop = time.time()
        # print("* Output file writed")
        return time_stop - time_start

    def _lammpsExtractAtoms(self):
        self._rXYZ = self._lmp.numpy.extract_atom("x")
        self._rXYZ = np.array(self._rXYZ.T, order="F", dtype=np.float32)
        self._rXYZPtr = self._rXYZ.ctypes.data_as(ct.POINTER(ct.c_float))
