
    forAll(sootRRCFD, celli)
    {
        sootRRCFD[celli] = 0.0;
        rhosFvRRCFD[celli] = 0.0;
        cNpRRCFD[celli] = 0.0;
    }

    sootRRCFD.correctBoundaryConditions();
    rhosFvRRCFD.correctBoundaryConditions();
    cNpRRCFD.correctBoundaryConditions();

    dieselSoot->calculate();
