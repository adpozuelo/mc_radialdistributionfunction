# MC_RadialDistributionFunction

## Monte Carlo Radial Distribution Function

Monte Carlo Radial Distribution Function is software that, from a given configuration, calculates the average Radial Distribution Function.
After calculating the Radial Distribution Function, using the Monte Carlo method, this software optimizes the pair coefficients of the given potential to find their original values. As a cost function, the mean square error minimization with respect to the previously generated Radial Distribution Function is used.

## Requisites

- [ ] [Python](https://www.python.org/) >= 3.6 version with [Numpy](https://numpy.org/) and [Matplotlib](https://matplotlib.org/) support.
- [ ] [LAMMPS](https://docs.lammps.org/Manual.html) with [GPU](https://docs.lammps.org/Speed_gpu.html) and [Python](https://docs.lammps.org/Python_install.html) support.
- [ ] [NVIDIA HPC SDK](https://developer.nvidia.com/hpc-sdk).

## Installation and running

Installation (e.g. Lennard Jones):

```
git clone https://git.csic.es/smcm/mc_radialdistributionfunction.git
cd mc_radialdistributionfunction/lennard_jones
make
```

Generating base Radial Distribution Function:

```
python3 main_rdf.py
```

Optimizing the pair coefficients of the potential:

```
python3 main_rdfmc.py
```

## Visualization of results

```
python3 plot_results.py
```
