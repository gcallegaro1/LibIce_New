if (adjustTimeStep)
{
    scalar maxDeltaTFact = maxCo/(CoNum + SMALL);
    scalar deltaTFact = min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

    runTime_.setDeltaT
    (
        min
        (
            deltaTFact*runTime_.deltaT().value(),
            maxDeltaT
        )
    );

    Info<< "deltaT = " <<  runTime_.deltaT().value() << endl;
}

