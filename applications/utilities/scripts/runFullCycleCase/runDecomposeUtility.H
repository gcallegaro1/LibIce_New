// ****** RUN decompose utility

Info << "--> Decomposing case: " << caseName << endl;

string cmd = "";
    
cmd = decomposeUtilityName;
cmd += " -case "+caseName;
cmd += " -force";
cmd += " > "+caseName+"/"+decomposeUtilityName+".log";

label iDecompose = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);

if(iDecompose != 0)
{
    Info<< "Error, solver aborted at "
        << cmd << " aborted" << endl;
    return 1;
}
