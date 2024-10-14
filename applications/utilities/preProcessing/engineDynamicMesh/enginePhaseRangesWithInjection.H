if(injPhase)
{
    if(minCALimitCurrPhase < ordSOI)
    {
        minCALimitCurrPhase = ordSOI;
    }
    
    if(maxCALimitCurrPhase > ordEOI)
    {
        maxCALimitCurrPhase = ordEOI;
    }
}
else
{
    if(ordFTime < ordSOI)
    {
        if(maxCALimitCurrPhase > ordSOI)
        {
            maxCALimitCurrPhase = ordSOI;
        }
    }
    else
    {
        if(minCALimitCurrPhase < ordEOI)
        {
            minCALimitCurrPhase = ordEOI;
        }
    }   
}
   
//REMPOVE OUTPUTS!! <----------
Info << nl << tab << "---> Current phase = " << currPhaseNameWithInjection << endl;
Info << tab << "---> minCALimitCurrPhase = " << minCALimitCurrPhase << endl;
Info << tab << "---> maxCALimitCurrPhase = " << maxCALimitCurrPhase << nl << endl;
