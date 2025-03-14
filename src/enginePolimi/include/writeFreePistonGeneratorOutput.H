if(isFreePiston)
{
    freePistonLinearGenerator& fplg = static_cast<freePistonLinearGenerator&>(runTimePtr());
    GasSpringOut    << runTime.timeName()
                << fplg.pGasSpring()
                << fplg.VGasSpring()
                << endl;
} 

