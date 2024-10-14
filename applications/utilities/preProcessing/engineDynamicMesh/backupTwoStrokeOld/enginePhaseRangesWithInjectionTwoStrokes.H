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
    
    if(minCALimitCurrPhase2 < ordSOI2)
    {
        minCALimitCurrPhase2 = ordSOI2;
    }
    
    if(maxCALimitCurrPhase2 > ordEOI2)
    {
        maxCALimitCurrPhase2 = ordEOI2;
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
        if(ordFTime < ordSOI2)
        {
            if(minCALimitCurrPhase < ordEOI)
            {
                minCALimitCurrPhase = ordEOI;
            }
            
            if(maxCALimitCurrPhase2 > ordSOI2)
            {
                maxCALimitCurrPhase2 = ordSOI2;
            }    
        }
        else
        {
            if(minCALimitCurrPhase2 < ordEOI2)
            {
                minCALimitCurrPhase2 = ordEOI2;
            }
        }        
    }   
}
   
//REMPOVE OUTPUTS!! <----------
Info << nl << "    ---> Current phase = " << currPhaseNameWithInjection << endl;
Info << "    ---> minCALimitCurrPhase = " << minCALimitCurrPhase << endl;
Info << "    ---> maxCALimitCurrPhase = " << maxCALimitCurrPhase << endl;
Info << "    ---> minCALimitCurrPhase2 = " << minCALimitCurrPhase2 << endl;
Info << "    ---> maxCALimitCurrPhase2 = " << maxCALimitCurrPhase2 << nl << endl;
