// * * Create baffles AFTER mesh deformation * * //

//- Copy and Run the createPatch to change patches names to be coupled
cmd = "cp system/include/createPatchDictForBaffles/createPatchDictForBaffles_"+ word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/createPatchDictForBaffles #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "createPatch -case case"+angle;
cmd += " -overwrite";
cmd += " -dict system/createPatchDictForBaffles";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- Copy and Run topoSet
cmd = "cp system/include/topoSetDict/ports/faceZones/topoSetDict_faceZones_"+ word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/topoSetDict_faceZones";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "topoSet -case case"+angle;
cmd += " -dict system/topoSetDict_faceZones";
Info << "cmd = " << cmd << endl;
systemc(cmd);
    
    
//- Copy and Run createBaffles
cmd = "cp system/include/createBafflesDict/createBafflesDict_"+ word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/createBafflesDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "createBaffles -case case"+angle;
cmd += " -overwrite";
cmd += " -dict system/createBafflesDict";
systemc(cmd);
