// * * Create baffles BEFORE mesh deformation * * //

//- Copy and Run the createPatch to change patches names to be coupled
cmd = "cp baseMesh/system/patchDictForBaffles/createPatchDictForBaffles_"+ word(enginePhaseName[currentPhase]);
cmd += " baseMesh/system/createPatchDictForBaffles #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "createPatch -case baseMesh";
cmd += " -overwrite";
cmd += " -dict system/createPatchDictForBaffles";
cmd += " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- Copy and Run topoSet
cmd = "cp baseMesh/system/topoDict/ports/faceZones/topoSetDict_faceZones_"+ word(enginePhaseName[currentPhase]);
cmd += " baseMesh/system/topoSetDict_faceZones #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "topoSet -case baseMesh";
cmd += " -dict system/topoSetDict_faceZones";
cmd += " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
    
//- Run createBaffles
cmd = "createBaffles -case baseMesh";
cmd += " -overwrite";
cmd += " -dict system/bafflesDict/createBafflesDict_"+ word(enginePhaseName[currentPhase]);
cmd += " #"+angle;
systemc(cmd);




//- Move topoSetDict_faceZones to current mesh case
cmd = "mv baseMesh/system/topoSetDict_faceZones";
cmd += " case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);
    
    
//- Copy createBafflesDict to current mesh case
cmd = "cp system/include/createBafflesDict/createBafflesDict_"+ word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/createBafflesDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);
