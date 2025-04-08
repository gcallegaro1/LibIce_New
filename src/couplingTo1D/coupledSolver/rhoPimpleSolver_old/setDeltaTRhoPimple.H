if (adjustTimeStep_)
{
    scalar maxDeltaTFact = maxCo_/(CoNum + SMALL);
    scalar deltaTFact = min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

    runTime_.setDeltaT
    (
        min
        (
            deltaTFact*runTime_.deltaTValue(),
            maxDeltaT_
        )
    );

    Info<< "deltaT = " <<  runTime_.deltaTValue() << endl;
}

