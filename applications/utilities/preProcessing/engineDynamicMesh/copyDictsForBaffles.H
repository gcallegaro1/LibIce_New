// **** Copy dicts for baffles creation

//Position createPatchDictForBaffles
cmd = "cp system/include/createPatchDictForBaffles/createPatchDictForBaffles_"+currPhaseName;
cmd += " "+caseSystemFolder+"/createPatchDictForBaffles";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//Position topoSetDict_faceZones
cmd = "cp system/include/topoSetDict/ports/faceZones/topoSetDict_faceZones_"+currPhaseName;
cmd += " "+caseSystemFolder+"/topoSetDict_faceZones";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//Position createBafflesDict
cmd = "cp system/include/createBafflesDict/createBafflesDict_"+currPhaseName;
cmd += " "+caseSystemFolder+"/createBafflesDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);
