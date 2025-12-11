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
densityRef = 0.015095628757617515
radiusRef = 16.0

x = data[:, 0].astype(dtype=np.int32)
mse = data[:, 1]
densityPred = data[:, 2]
densityRef = np.full(densityPred.shape, densityRef, dtype=np.float32)
radiusPred = data[:, 3]
radiusRef = np.full(radiusPred.shape, radiusRef, dtype=np.float32)

fig = plt.figure(figsize=(12, 14))
axes = [plt.subplot2grid((4, 1), (row, 0), colspan=1, rowspan=1) for row in range(4)]

axes[0].plot(x, mse, "b-", label="Mean Square Error")
axes[0].set_title("Monte Carlo RDF (intercluster)", fontsize=16)
axes[0].legend()

axes[1].plot(x, densityPred, "b-", label="Density Optim")
axes[1].plot(x, densityRef, "r-", label="Density Base")
axes[1].legend()
axes[1].set_ylabel(r"$(gr/mol)/\AA^3$")

axes[2].plot(x, radiusPred, "b-", label="Radius Optim")
axes[2].plot(x, radiusRef, "r-", label="Radius Base")
axes[2].legend()
axes[2].set_ylabel(r"$\AA$")

for ax in axes[:3]:
    ax.set_xlabel("Steps")

data = np.loadtxt("rdf.dat.ref", dtype=np.float32)
x = data[:, 0]
x_len = round(len(x) * 1.0)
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
