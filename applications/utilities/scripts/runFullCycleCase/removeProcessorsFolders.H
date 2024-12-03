// ****** REMOVE processors folders

string cmd;

Info << "--> Clean processor folders <--" << endl;

cmd = "rm -rf ";
cmd += caseName+"/processor*";

label cleanProcFolders = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
if(cleanProcFolders != 0)
{
    Info<< "Error, solver aborted at "
        << cmd << " aborted" << endl;
    return 1;
}
