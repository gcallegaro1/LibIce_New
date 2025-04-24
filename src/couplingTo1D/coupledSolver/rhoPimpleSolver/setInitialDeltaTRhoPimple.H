if (adjustTimeStep_)
{
    if ((runTime_.timeIndex() == 0) && (CoNum > SMALL))
    {
        runTime_.setDeltaT
        (
            min
            (
                maxCo_*runTime_.deltaTValue()/CoNum,
                min(runTime_.deltaTValue(), maxDeltaT_)
            )
        );
    }
}

