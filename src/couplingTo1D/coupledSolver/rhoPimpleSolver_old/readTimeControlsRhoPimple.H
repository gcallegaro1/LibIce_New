adjustTimeStep_ =
    runTime_.controlDict().lookupOrDefault("adjustTimeStep", false);

maxCo_ =
    runTime_.controlDict().lookupOrDefault<scalar>("maxCo", 1.0);

maxDeltaT_ =
    runTime_.controlDict().lookupOrDefault<scalar>("maxDeltaT", GREAT);

