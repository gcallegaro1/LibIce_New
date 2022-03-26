//- Detect the max/min crank angles of current engine phase

if(currentPhase == EXHAUST)
{
    minCALimitCurrPhase = EVO;
    
    if(ordEVC < ordIVO)
    {
        maxCALimitCurrPhase = ordEVC;
    }
    else
    {
        maxCALimitCurrPhase = ordIVO;
    }
}
else if(currentPhase == OVERLAP)
{
    minCALimitCurrPhase = ordIVO;
    maxCALimitCurrPhase = ordEVC;
}
else if(currentPhase == NO_OVERLAP)
{
    minCALimitCurrPhase = ordEVC;
    maxCALimitCurrPhase = ordIVO;
}
else if(currentPhase == INTAKE)
{
    if(ordIVO < ordEVC)
    {
        minCALimitCurrPhase = ordEVC;
    }
    else
    {
        minCALimitCurrPhase = ordIVO;
    }
    
    maxCALimitCurrPhase = ordIVC;
}
else if(currentPhase == COMPRESSION)
{
    minCALimitCurrPhase = ordIVC;
    
    if(twoStrokesEngine)
    {
        maxCALimitCurrPhase = ordEVO2;
    }
    else
    {
        maxCALimitCurrPhase = EVO+720;
    }
}
else
{
    if(twoStrokesEngine)
    {
        FatalErrorIn(args.executable())
                << "Not recognized engine phase of 1st two-stroke cycle --> impossible "
                   "to detect max/min crank angles of current engine phase!" << nl << nl
                << exit(FatalError);
    }
    else
    {
        FatalErrorIn(args.executable())
                << "Not recognized engine phase --> impossible "
                   "to detect max/min crank angles of current engine phase!" << nl << nl
                << exit(FatalError);
    }
}



if(twoStrokesEngine)
{
    if(currentPhase == EXHAUST)
    {
        minCALimitCurrPhase2 = ordEVO2;
        
        if(ordEVC2 < ordIVO2)
        {
            maxCALimitCurrPhase2 = ordEVC2;
        }
        else
        {
            maxCALimitCurrPhase2 = ordIVO2;
        }
    }
    else if(currentPhase == OVERLAP)
    {
        minCALimitCurrPhase2 = ordIVO2;
        maxCALimitCurrPhase2 = ordEVC2;
    }
    else if(currentPhase == NO_OVERLAP)
    {
        minCALimitCurrPhase2 = ordEVC2;
        maxCALimitCurrPhase2 = ordIVO2;
    }
    else if(currentPhase == INTAKE)
    {
        if(ordIVO2 < ordEVC2)
        {
            minCALimitCurrPhase2 = ordEVC2;
        }
        else
        {
            minCALimitCurrPhase2 = ordIVO2;
        }
        
        maxCALimitCurrPhase2 = ordIVC2;
    }
    else if(currentPhase == COMPRESSION)
    {
        minCALimitCurrPhase2 = ordIVC2;
        maxCALimitCurrPhase2 = EVO+720;
    }
    else
    {
        FatalErrorIn(args.executable())
                << "Not recognized engine phase of 2nd two-stroke cycle --> impossible "
                   "to detect max/min crank angles of current engine phase!" << nl << nl
                << exit(FatalError);
    }
}

//REMPOVE OUTPUTS!! <----------
Info << nl << "    ---> Current phase = " << word(enginePhaseName[currentPhase]) << endl;
Info << "    ---> minCALimitCurrPhase = " << minCALimitCurrPhase << endl;
Info << "    ---> maxCALimitCurrPhase = " << maxCALimitCurrPhase << endl;
Info << "    ---> minCALimitCurrPhase2 = " << minCALimitCurrPhase2 << endl;
Info << "    ---> maxCALimitCurrPhase2 = " << maxCALimitCurrPhase2 << nl << endl;


