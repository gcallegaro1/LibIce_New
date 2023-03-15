// * * * Initialize fields for combustion solver * * * //

//--    Run setTabulatedFlameletFields with fullCycleInit option 
//      to initialize EGR fields from mixture stratification.
{
    string cmd;

    Info << "--> Initialize EGR fields from mixture stratification! <--" << endl;

    cmd = "";
    cmd += "setTabulatedFlameletFields -fullCycleInit -case ";
    cmd += "case";
    word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
    #include "getCaseName.H"

    Info << "Running " << cmd << endl;

    label copyTtoTu = runCommand(cmd, test);
    if(copyTtoTu != 0)
    {
        Info << "Error " << cmd << "aborted" << endl;
        return 1;
    }
}
