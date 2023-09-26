// **** Copy dicts for baffles creation

//Position createPatchDictForBaffles
cmd = "mv "+caseSystemFolder+"/include/createPatchDictForBaffles/createPatchDictForBaffles_"+currPhaseName;
cmd += " "+caseSystemFolder+"/createPatchDictForBaffles";
systemc(cmd,debug,writeOnlyCommands);

//Position topoSetDict_faceZones
cmd = "mv "+caseSystemFolder+"/include/topoSetDict/ports/faceZones/topoSetDict_faceZones_"+currPhaseName;
cmd += " "+caseSystemFolder+"/topoSetDict_faceZones";
systemc(cmd,debug,writeOnlyCommands);

//Position createBafflesDict
cmd = "mv "+caseSystemFolder+"/include/createBafflesDict/createBafflesDict_"+currPhaseName;
cmd += " "+caseSystemFolder+"/createBafflesDict";
systemc(cmd,debug,writeOnlyCommands);
