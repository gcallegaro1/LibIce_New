if(gasInjection && injectorMeshes && injPhase)
{
    //- Create soft link to "baseMesh/system/createEngineDict" folder of "createEngineSTLDict_enginePhaseInjection" dictionary
    cmd = "ln -s ../../../system/include/createEngineSTLDict/createEngineSTLDict_"+currPhaseNameWithInjection+" ";
    cmd += "baseMesh/system/createEngineDict/createEngineSTLDict_"+currPhaseNameWithInjection;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    //- Create soft link to "baseMesh/constant/triSurface" folder of "enginePhaseInjection.stl" file
    cmd = "ln -s ../../../constant/triSurface/"+currPhaseNameWithInjection+".stl ";
    cmd += "baseMesh/constant/triSurface/"+currPhaseNameWithInjection+".stl";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

cmd = "createEngineSTL -case baseMesh";
cmd += " -dict system/createEngineDict/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " # " + angle;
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

cmd = "ln -s crankAngle_"+angle;
cmd += ".stl ";
cmd += "case"+angle+"/constant/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);
