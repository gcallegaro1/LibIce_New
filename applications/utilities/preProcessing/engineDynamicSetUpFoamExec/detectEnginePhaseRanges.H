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
    maxCALimitCurrPhase = EVO+720;
}
else
{
    FatalErrorIn(args.executable())
            << "Not recognized engine phase --> impossible "
               "to detect max/min crank angles of current engine phase!" << nl << nl
            << exit(FatalError);
}


if(!(gasInjection && injectorMeshes))
{
    //REMPOVE OUTPUTS!! <----------
    Info << nl << "    ---> Current phase = " << word(enginePhaseName[currentPhase]) << endl;
    Info << "    ---> minCALimitCurrPhase = " << minCALimitCurrPhase << endl;
    Info << "    ---> maxCALimitCurrPhase = " << maxCALimitCurrPhase << nl << endl;
}


