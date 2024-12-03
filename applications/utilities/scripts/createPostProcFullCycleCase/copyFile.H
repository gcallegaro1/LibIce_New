// ****** COPY file to target path

//- Define outside:
//  -) "sourceFilePath", as the path of the file to copy.
//  -) "toCopyPath", as the path of the file to copy.

{
    string cmd;

    cmd = "cp -r ";
    cmd += sourceFilePath+" ";
    cmd += toCopyPath;

    label copyFile = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(copyFile != 0)
    {
        Info<< "-> WARNING: impossible to carry out the following copy: "
            << cmd << endl;
    }
}

