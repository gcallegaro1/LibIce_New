cmd = "createEngineSTL -case baseMesh";
cmd += " -dict system/createEngineDict/createEngineSTLDict_"+word(enginePhaseName[currentPhase]);
cmd += " # " + angle;

Info << "cmd = " << cmd << endl;

systemc(cmd);

cmd = "cp baseMesh/constant/triSurface/crankAngle_"+angle;
cmd += ".stl ";
cmd += "baseMesh/stl/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mkdir case"+angle+"/constant/triSurface";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/constant/triSurface/crankAngle_"+angle;
cmd += ".stl ";
cmd += "case"+angle+"/constant/triSurface/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv baseMesh/constant/triSurface/crankAngle_"+angle;
cmd += ".stl ";
cmd += "baseMesh/constant/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp case"+angle+"/constant/triSurface/crankAngle_"+angle;
cmd += ".stl ";
cmd += "case"+angle+"/constant/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);
