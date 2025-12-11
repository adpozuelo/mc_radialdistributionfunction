from RadialDistributionFunction import RadialDistributionFunction
import time


def main():
    rdf = RadialDistributionFunction()
    runTime = rdf.loadConfigFile()
    runTime += rdf.writePotTable(rdf._radiusPerCluster, rdf._densityPerCluster)
    runTime += rdf.initLammps()
    runTime += rdf.initVariables()
    runTime += rdf.initRadialDistributionFunction()
    runTime += rdf.runRadialDistributionFunction()
    runTime += rdf.cleanRadialDistributionFunction()
    runTime += rdf.writeOutput()

    minutes, seconds = divmod(runTime, 60.0)
    hours, minutes = divmod(minutes, 60.0)
    days, hours = divmod(hours, 24.0)
    print(
        f"# Total wall time: {runTime:.2f}s => "
        f"{int(days)}d{int(hours)}h{int(minutes)}m{int(seconds)}s"
    )


if __name__ == "__main__":
    main()
