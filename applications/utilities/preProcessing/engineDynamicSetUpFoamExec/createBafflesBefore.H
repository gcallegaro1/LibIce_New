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


//- Run topoSet
cmd = "topoSet -case baseMesh";
cmd += " -dict system/topoDict/ports/faceZones/topoSetDict_faceZones_"+ word(enginePhaseName[currentPhase]);
cmd += " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
    
//- Run createBaffles
cmd = "createBaffles -case baseMesh";
cmd += " -overwrite";
cmd += " -dict system/bafflesDict/createBafflesDict_"+ word(enginePhaseName[currentPhase]);
cmd += " #"+angle;
systemc(cmd);
