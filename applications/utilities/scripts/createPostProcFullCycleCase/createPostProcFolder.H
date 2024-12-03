// ****** CREATE post-processing folder at path 

//- Define outside:
//  -) "postProcFolderPath", as the path of the folder to create.

{
    string cmd;

    cmd = "mkdir "+postProcFolderPath;

    label createPostProcFolder = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(createPostProcFolder != 0)
    {
        Info<< "Error, utility aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
}

