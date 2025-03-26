if(isFreePiston)
{
    freePistonLinearGenerator& fplg = static_cast<freePistonLinearGenerator&>(runTimePtr());
    GasSpringOut    << runTime.timeName() << "\t"
                << fplg.pGasSpring() << "\t"
                << fplg.VGasSpring() << "\t"
                << endl;
} 

