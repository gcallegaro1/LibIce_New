// **** Create the STL file for the desired mesh test

Info<< "--------------------------------" << endl;
Info<< "    Creating the STL file for the desired crank angle" << endl;
Info<< "--------------------------------" << endl;

cmd = "createEngineSTL -case "+caseName;
cmd += " -dict system/include/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += currPhaseName;
}
cmd += " > "+caseName+"/createEngineSTL.log";
systemc(cmd,debug,writeOnlyCommands);

cmd = "cp "+caseConstantFolder+"/triSurface/crankAngle_"+angle+".stl "+caseConstantFolder+"/triSurface/geometry.stl";
systemc(cmd,debug,writeOnlyCommands);

if(additionalSTLSurf)
{
    forAll(additionaSTLSurfNames, nameI)
    {
        word STLNameI = additionaSTLSurfNames[nameI];
        
        cmd = "ln -s ../../../constant/triSurface/"+STLNameI+".stl ";
        cmd += caseConstantFolder+"/triSurface/"+STLNameI+".stl";
        systemc(cmd,debug,writeOnlyCommands);
    }
}
