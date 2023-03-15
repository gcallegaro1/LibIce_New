// * * * Decompose initial case when start multi-cycle simulation * * * * //

cmd = "";

cmd += decomposeUtilityName;
cmd += " -case ";
cmd += " case";
word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#include "getCaseName.H"
cmd += " -force";

Info << "Running " << cmd << endl;

label iDecompose = runCommand(cmd, test);
if(iDecompose != 0)
{
    Info << "Error " << cmd << "aborted" << endl;
    return 1;
}
