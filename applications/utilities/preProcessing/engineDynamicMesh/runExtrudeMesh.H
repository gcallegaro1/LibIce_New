// **** Run extrudeMesh

cmd = "extrudeMesh -case "+caseName;
cmd += " > "+caseName+"/extrudeMesh.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
