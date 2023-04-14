// **** Create the faceSets to be copuled

Info<< "    ---> Changing patches names to be coupled on latest time mesh" << nl << endl;

//- Run createPatch to have the consistency with respect to cellMotionU
cmd = "createPatch -case "+caseName;
cmd += " -overwrite";
cmd += " -dict system/createPatchDictForBaffles";
cmd += " > "+caseName+"/ports_createPatchForBaffles.log";
systemc(cmd,debug,writeOnlyCommands);


Info<< "    ---> Running topoSet on latest time mesh to create the faceZones to be coupled" << nl << endl;

//- Run topoSet
cmd = "topoSet -case "+caseName;
cmd += " -latestTime";
cmd += " -dict system/topoSetDict_faceZones";
cmd += " > "+caseName+"/ports_topoSet_faceZones.log";
systemc(cmd,debug,writeOnlyCommands);


Info<< "    ---> Running createBaffles on latest time mesh to couple the liner with the ports" << nl << endl;
    
//- Run createBaffles
cmd = "createBaffles -case "+caseName;
cmd += " -overwrite";
cmd += " -dict system/createBafflesDict";
cmd += " > "+caseName+"/ports_createBaffles.log";
systemc(cmd,debug,writeOnlyCommands);
