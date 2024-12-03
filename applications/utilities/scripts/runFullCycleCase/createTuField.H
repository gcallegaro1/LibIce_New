// ****** CREATE Tu field as copy of mapped T field

string cmd;

Info << "--> Create Tu field as copy of mapped T field! <--" << endl;

word startTimeName = Foam::name(caseStartTime);

cmd = "cp "+caseName+"/"+startTimeName+"/T ";
cmd += caseName+"/"+startTimeName+"/Tu";

label copyTtoTu = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
if(copyTtoTu != 0)
{
    Info<< "Error, solver aborted at "
        << cmd << " aborted" << endl;
    return 1;
}
