// **** Clean the folder from previous snappyHexMesh test

Info<< "--------------------------------" << endl;
Info<< "    Cleaning from previous snappyHexMesh test" << endl;
Info<< "--------------------------------" << endl;

cmd = "mkdir backupPortsMesh";
systemc(cmd,debug,writeOnlyCommands);

cmd = "mv "+lastPortsMeshName+"/constant ";
cmd += lastPortsMeshName+"/system ";
cmd += "backupPortsMesh";
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+lastPortsMeshName+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv backupPortsMesh/* ";
cmd += lastPortsMeshName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf backupPortsMesh";
systemc(cmd,debug,writeOnlyCommands);
