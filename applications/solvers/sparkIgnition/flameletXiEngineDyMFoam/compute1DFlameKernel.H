//- Evolve 1D flame kernel only during 1st pimple corrector loop
if(firstPimpleCorrLoop)
{
    deltaLThermMean = deltaLTherm.weightedAverage(mesh.V()).value();

    if(foundPrechamber)
    {
        deltaLThermMean = chamberVolumeAverage(deltaLTherm, mesh, "prechamberCells");    
    }

    monoDimFlameKernels[0]().evolve();
}

Info    << "flameRadius = " << monoDimFlameKernels[0]().flameRadius()
        << ", wrinklingFactor = " << wrinklingFactor
        << ", XiEqStarIgnition = " << XiEqStarIgnition[0]
        << ", XiEqIgnition = " << stretch.value() + wrinklingFactor*::pow(stretch.value(),0.5)*(XiEqStarIgnition[0] - 1.0) << endl;
