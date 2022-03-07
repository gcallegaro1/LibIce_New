// **** Create the TOPOSET TEST

Info<< "--------------------------------" << endl;
Info<< "    Running topoSet utility on final mesh to check the topological sets" << endl;


//- Run topoSet
cmd = "topoSet -case "+caseName;
cmd += " -latestTime";
cmd += " -dict system/topoSetDict";
cmd += " > "+caseName+"/topoSet.log";
systemc(cmd,debug,writeOnlyCommands);

Info<< "--------------------------------" << endl;
