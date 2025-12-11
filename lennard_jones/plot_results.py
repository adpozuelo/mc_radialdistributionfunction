import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import os
from sys import platform

if platform == "win32":
    unicodeVar = "utf-16"
else:
    unicodeVar = "utf-8"

matplotlib.use("Agg")
matplotlib.rcParams.update({"font.size": 16})

data = np.loadtxt("rdfmc_output.dat", dtype=np.float32)
epsilonRef = sigmaRef = 0.0
with open("init.lammps.nvt", "r") as file:
    for line in file:
        if line.startswith("pair_coeff"):
            line_splitted = line.split()
            epsilonRef = float(line_splitted[3])
            sigmaRef = float(line_splitted[4])

x = data[:, 0].astype(dtype=np.int32)
mse = data[:, 1]
epsilonPred = data[:, 2]
epsilonRef = np.full(epsilonPred.shape, epsilonRef, dtype=np.float32)
sigmaPred = data[:, 3]
sigmaRef = np.full(sigmaPred.shape, sigmaRef, dtype=np.float32)

fig = plt.figure(figsize=(12, 14))
axes = [plt.subplot2grid((4, 1), (row, 0), colspan=1, rowspan=1) for row in range(4)]

axes[0].plot(x, mse, "b-", label="Mean Square Error")
axes[0].set_title("Monte Carlo RDF (Lennard Jones)", fontsize=16)
axes[0].legend()

axes[1].plot(x, epsilonPred, "b-", label="Epsilon Optim")
axes[1].plot(x, epsilonRef, "r-", label="Epsilon Base")
axes[1].legend()
axes[1].set_ylabel(r"$kcal/mol$")

axes[2].plot(x, sigmaPred, "b-", label="Sigma Optim")
axes[2].plot(x, sigmaRef, "r-", label="Sigma Base")
axes[2].legend()
axes[2].set_ylabel(r"$\AA$")

for ax in axes[:3]:
    ax.set_xlabel("Steps")

data = np.loadtxt("rdf.dat.ref", dtype=np.float32)
x = data[:, 0]
x_len = round(len(x) * 0.4)
x = x[:x_len]
gdrRef = data[:x_len, 1]
data = np.loadtxt("rdf_min.dat", dtype=np.float32)
gdrPred = data[:x_len, 1]

axes[3].plot(x, gdrPred, "b-", label="RDF Optim")
axes[3].plot(x, gdrRef, "r-", label="RDF Base")
axes[3].legend()
axes[3].set_xlabel(r"$\AA$")

plt.subplots_adjust(wspace=0.5, hspace=0.5)
plt.savefig("mc_rdf.svg")
plt.savefig("mc_rdf.png")
plt.close(fig)
