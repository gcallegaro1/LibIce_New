scalar      EVO2 = 0;
scalar      EVC2 = 0;
scalar      IVO2 = 0;
scalar      IVC2 = 0;

scalar minCALimitCurrPhase2 = -1.0;
scalar maxCALimitCurrPhase2 = -1.0;

if(twoStrokesEngine)
{
    //EVO2
    if(EVO < 360)
    {
        EVO2 = EVO+360;
    }
    else
    {
        EVO2 = EVO-360;
    }
    
    //EVC2
    if(EVC < 360)
    {
        EVC2 = EVC+360;
    }
    else
    {
        EVC2 = EVC-360;
    }
    
    //IVO2
    if(IVO < 360)
    {
        IVO2 = IVO+360;
    }
    else
    {
        IVO2 = IVO-360;
    }
    
    //IVC2
    if(IVC < 360)
    {
        IVC2 = IVC+360;
    }
    else
    {
        IVC2 = IVC-360;
    }
}
