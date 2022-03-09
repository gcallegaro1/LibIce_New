// **** Clean the folder from previous snappyHexMesh test

Info<< "--------------------------------" << endl;
Info<< "    Cleaning from previous snappyHexMesh test" << endl;
Info<< "--------------------------------" << endl;

cmd = "mkdir backupMesh";
systemc(cmd,debug,writeOnlyCommands);

cmd = "mv "+caseName+"/constant ";
cmd += caseName+"/system ";
cmd += "backupMesh";
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseName+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv backupMesh/* ";
cmd += caseName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf backupMesh";
systemc(cmd,debug,writeOnlyCommands);
