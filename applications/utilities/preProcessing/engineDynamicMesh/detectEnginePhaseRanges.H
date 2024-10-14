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
    maxCALimitCurrPhase = EVO + engineCycles.cycleDuration();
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
    //Info<< nl << tab << "---> Current phase = " << word(enginePhaseName[currentPhase]) << endl;
    Info<< nl << tab << "---> minCALimitCurrPhase = " << minCALimitCurrPhase << endl;
    Info<< tab << "---> maxCALimitCurrPhase = " << maxCALimitCurrPhase << nl << endl;
}


