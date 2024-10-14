// **** Run blockMesh
Info<< "---> Running blockMesh utility to create the background mesh" << endl;

cmd = "blockMesh -case "+caseName;
cmd += " > "+caseName+"/blockMesh.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
