// **** Run topoSet
Info<< "---> Running topoSet utility to create the topological sets" << endl;

cmd = "topoSet -case "+caseName;
if(meshTest)
{
    //- Act on latest mesh ONLY if under mesh testing
    cmd += " -latestTime";
}
cmd += " -dict system/topoSetDict";
cmd += " > "+caseName+"/topoSet.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
