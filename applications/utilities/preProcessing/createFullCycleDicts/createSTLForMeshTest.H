// **** Create the STL file for the desired mesh test

Info<< "--------------------------------" << endl;
Info<< "    Creating the STL file for the desired crank angle" << endl;
Info<< "--------------------------------" << endl;

cmd = "createEngineSTL -case "+caseName;
cmd += " -dict system/include/createEngineSTLDict_"+currPhaseName;
cmd += " > "+caseName+"/createEngineSTL.log";
systemc(cmd,debug,writeOnlyCommands);

cmd = "cp "+caseConstantFolder+"/triSurface/crankAngle_"+angle+".stl "+caseConstantFolder+"/triSurface/geometry.stl";
systemc(cmd,debug,writeOnlyCommands);
