bool isFreePiston = false;

if(isA<freePistonLinearGenerator>(runTime))
{
    isFreePiston = true;
    freePistonLinearGenerator& fplg = static_cast<freePistonLinearGenerator&>(runTimePtr());
    Switch initializeGasSpring = false;
    if(runTime.engineDict().found("initializeGasSpring"))
    {
        initializeGasSpring = Switch(runTime.engineDict().lookup("initializeGasSpring"));
    }
    if(initializeGasSpring)
    {
        fplg.setGasSpringVolume();
    }
} 

