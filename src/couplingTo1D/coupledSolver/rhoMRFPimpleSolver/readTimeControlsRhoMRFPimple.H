Switch adjustTimeStep
(
    runTime_.controlDict().lookup("adjustTimeStep")
);

scalar maxCo
(
    readScalar(runTime_.controlDict().lookup("maxCo"))
);

scalar maxDeltaT = GREAT;

if (runTime_.controlDict().found("maxDeltaT"))
(
    maxDeltaT = readScalar(runTime_.controlDict().lookup("maxDeltaT"))
);
