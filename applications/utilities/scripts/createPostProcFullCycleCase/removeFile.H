// ****** REMOVE file at path 

//- Define outside:
//  -) "fileToRemovePath", as the path of the file to remove.

{
    string cmd;

    cmd = "rm -rf "+fileToRemovePath;

    label removeFile = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(removeFile != 0)
    {
        Info<< "Error, utility aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
}

