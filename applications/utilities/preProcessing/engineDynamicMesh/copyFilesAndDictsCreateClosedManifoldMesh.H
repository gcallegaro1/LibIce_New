// **** Copy files and dicts necessary for the closed manifold mesh generation

Info<< "--------------------------------" << endl;
Info<< tab << "Copying files and dictionaries for the '" << lastClosedManIMeshName << "' case" << nl << endl;


//- Create the folder
string cmd = "mkdir "+lastClosedManIMeshName;   
Info << "cmd = " << cmd << endl;
systemc(cmd);

if(!meshTest)
{
    //- --> Do not create angleTime initial folder ONLY if under mesh testing
    string cmd = "mkdir "+lastClosedManIMeshName+"/"+angleTime;   
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

cmd = "mkdir "+lastClosedManIMeshConstantFolder;   
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mkdir "+lastClosedManIMeshSystemFolder;   
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- Copy useful files and dicts
//- --> Copy what is needed into "constant" folder
cmd = "cp -r "+initialCase+"/constant/* "+lastClosedManIMeshConstantFolder;               
systemc(cmd);
cmd = "mv "+lastClosedManIMeshConstantFolder+"/engineGeometry ";
cmd += lastClosedManIMeshConstantFolder+"/fvOptions ";
cmd += lastClosedManIMeshConstantFolder+"/include ";
cmd += lastClosedManIMeshName;
systemc(cmd);
cmd = "rm -rf "+lastClosedManIMeshConstantFolder+"/*";
systemc(cmd);
cmd = "mv "+lastClosedManIMeshName+"/engineGeometry ";
cmd += lastClosedManIMeshName+"/fvOptions ";
cmd += lastClosedManIMeshName+"/include ";
cmd += lastClosedManIMeshConstantFolder;
systemc(cmd);

//- --> Copy the engineTopoChangerMesh from the 
//      "engineTopoChangerMeshDicts/staticEngineMesh" folder
cmd = "cp constant/include/engineTopoChangerMeshDicts/";
cmd += "staticEngineMesh/engineTopoChangerMesh ";
cmd += lastClosedManIMeshConstantFolder+"/include/engineTopoChangerMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy what is needed into "system" folder
cmd = "cp -r "+initialCase+"/system/* "+lastClosedManIMeshSystemFolder;               
systemc(cmd);
cmd = "mv "+lastClosedManIMeshSystemFolder+"/functionObjects ";
cmd += lastClosedManIMeshSystemFolder+"/decomposeParDict ";
cmd += lastClosedManIMeshSystemFolder+"/fvSchemes ";
cmd += lastClosedManIMeshSystemFolder+"/fvSolution ";
cmd += lastClosedManIMeshSystemFolder+"/meshControl ";
cmd += lastClosedManIMeshSystemFolder+"/numberOfProcessors ";
cmd += lastClosedManIMeshName;
systemc(cmd);
cmd = "rm -rf "+lastClosedManIMeshSystemFolder+"/*";
systemc(cmd);
cmd = "mv "+lastClosedManIMeshName+"/functionObjects ";
cmd += lastClosedManIMeshName+"/decomposeParDict ";
cmd += lastClosedManIMeshName+"/fvSchemes ";
cmd += lastClosedManIMeshName+"/fvSolution ";
cmd += lastClosedManIMeshName+"/meshControl ";
cmd += lastClosedManIMeshName+"/numberOfProcessors ";
cmd += lastClosedManIMeshSystemFolder;
systemc(cmd);

//- --> Change "functionObjects" link to "functionObjectsClosedManifolds"
cmd = "ln -sf ../../../system/functionObjectsClosedManifolds ";
cmd += lastClosedManIMeshSystemFolder+"/functionObjects";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> STL file is already prepared as "geometry.stl" inside
//      caseName/constant folder from previous "createSTL.H"
cmd = "mkdir "+lastClosedManIMeshConstantFolder+"/triSurface";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//- --> Create a link to the iTime STL just created
//      inside caseName/constant folder.
cmd = "ln -sf ../../../../"+caseConstantFolder+"/triSurface/crankAngle_"+angle+".stl ";
cmd += lastClosedManIMeshConstantFolder+"/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the controlDict from the template
cmd = "cp system/include/controlDictTemplate ";
cmd += lastClosedManIMeshSystemFolder+"/controlDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy "blockMeshDict" from "system/meshControl" folder for mesh generation
cmd = "ln -sf ../../../system/meshControl/blockMeshDict "+lastClosedManIMeshSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the "surfaceFeaturesDict" for mesh control
cmd = "ln -sf ../../../system/include/surfaceFeaturesDict "+lastClosedManIMeshSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the detected snappyHexMeshDict
cmd = "cp "+pathForSnappyDicts+lastSnappyDictForClosedManI+" ";
cmd += lastClosedManIMeshSystemFolder+"/snappyHexMeshDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the changeDictionaryDict
cmd = "cp system/meshControl/changeDictionaryDict/"+closedManIMeshName+"/changeDictionaryDict_";
if(gasInjection && injPhase)
{
    //- To be done always in case of injection, 
    //  also if the mesh is not generated specifically for the injection process.
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+lastClosedManIMeshSystemFolder+"/changeDictionaryDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the createPatchDict
cmd = "cp system/meshControl/createPatchDict/"+closedManIMeshName+"/createPatchDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+lastClosedManIMeshSystemFolder+"/createPatchDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


