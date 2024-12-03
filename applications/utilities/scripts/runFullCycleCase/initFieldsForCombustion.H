// * * * Initialize fields for combustion solver * * * //

//--    Run setTabulatedFlameletFields with fullCycleInit option 
//      to initialize EGR fields from mixture stratification.
{
    string cmd;

    Info << "--> Initialize EGR fields from mixture stratification! <--" << endl;
    
    cmd = "setTabulatedFlameletFields -fullCycleInit -case "+caseName;
    cmd += " > "+caseName+"/setTabulatedFlameletFields.log";

    label iSetTabFF = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);
    
    if(iSetTabFF != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
}
