// **** Run surfaceFeatures
Info<< "---> Running surfaceFeatures utility to identify sharp edges" << endl;

cmd = "surfaceFeatures -case "+caseName;
cmd += " > "+caseName+"/surfaceFeatures.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
