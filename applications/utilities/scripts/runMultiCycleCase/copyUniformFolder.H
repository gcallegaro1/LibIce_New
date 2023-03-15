// * * Copy "uniform" folder to allow ignition solver restart

cmd += "cp -r ";
cmd += "case";
word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#include "getCaseName.H"
cmd += "/";
cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
cmd += "/uniform";

cmd += " case";
angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0 );
#include "getCaseName.H"
cmd += "/";
cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
cmd += "/uniform";


Info << "Running " << cmd << endl;

label i31 = runCommand(cmd, test);
if(i31 != 0)
{
    Info << "Error " << cmd << "aborted" << endl;
    return 1;
}
