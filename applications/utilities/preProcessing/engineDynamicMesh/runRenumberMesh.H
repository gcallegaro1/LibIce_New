// **** Run renumberMesh
Info<< "---> Running renumberMesh utility to optimize parallel computing" << endl;

cmd = "renumberMesh -overwrite -case "+caseName;
cmd += " > "+caseName+"/renumberMesh.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
