// ****** CHECK if setFields has to be run

if(setTheFields[iMesh] == true)
{
    Info << "--> Detected setFields for case '" << caseName << "'" << endl;
    
    string cmd = "";
    
    cmd = "setFields -case "+caseName;
    cmd += " > "+caseName+"/setFields.log";

    label iSetField = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);
    
    if(iSetField != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
}
