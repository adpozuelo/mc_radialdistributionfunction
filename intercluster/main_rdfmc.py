from RadialDistributionFunctionMonteCarlo import RadialDistributionFunctionMonteCarlo


def main():
    rdf = RadialDistributionFunctionMonteCarlo()

    runTime = rdf.loadConfigFile()
    runTime += rdf.writePotTable(rdf._radiusPerCluster, rdf._densityPerCluster)
    runTime += rdf.initLammps()
    runTime += rdf.initVariables()
    runTime += rdf.initRadialDistributionFunction()
    runTime += rdf.runMonteCarlo()
    runTime += rdf.cleanRadialDistributionFunction()

    minutes, seconds = divmod(runTime, 60.0)
    hours, minutes = divmod(minutes, 60.0)
    days, hours = divmod(hours, 24.0)
    print(
        f"# Total wall time: {runTime:.2f}s => {int(days)}d{int(hours)}h{int(minutes)}m{int(seconds)}s"
    )


if __name__ == "__main__":
    main()
