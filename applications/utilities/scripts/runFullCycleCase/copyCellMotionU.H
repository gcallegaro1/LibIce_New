// ****** COPY cellMotionU field

{
    string cmd;

    Info << "--> Copy cellMotionU <--" << endl;

    word startTimeName = Foam::name(caseStartTime);

    cmd = "cp init/0/cellMotionU ";
    cmd += caseName+"/"+startTimeName;

    label copyCellMotionU = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(copyCellMotionU != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
}
