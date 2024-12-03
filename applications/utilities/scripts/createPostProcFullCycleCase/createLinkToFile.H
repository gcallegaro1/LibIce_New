// ****** CREATE link from "pathToTargetFile" to "pathToLink"

//- Define outside:
//  -) "pathToLink", as the absolute path of the file to link.
//  -) "pathToTargetFile", as the relative or absolute path of the target file.

{
    string cmd = "ln -sf ";

    if(copyFiles)
    {
        cmd = "cp -r ";
    }
    
    if(hardLinks)
    {
        cmd = "ln ";   
    }
    
    cmd += pathToLink+" "+pathToTargetFile;

    label createLink = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(createLink != 0)
    {
        Info<< "-> WARNING: impossible to carry out the following operation: "
            << cmd << endl;
    }//WARNING! --> evaluate if raise an error. If yes, handle link or copies of files including '(' and/or ')'
}

