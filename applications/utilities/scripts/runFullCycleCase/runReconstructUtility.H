// ****** RUN reconstruct utility

Info << "--> Reconstructing case: " << caseName << endl;

string cmd = "";
    
cmd = reconstructUtilityName;
cmd += " -case "+caseName;
cmd += " > "+caseName+"/"+reconstructUtilityName+".log";

label iReconstruct = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);

if(iReconstruct != 0)
{
    Info<< "Error, solver aborted at "
        << cmd << " aborted" << endl;
    return 1;
}
