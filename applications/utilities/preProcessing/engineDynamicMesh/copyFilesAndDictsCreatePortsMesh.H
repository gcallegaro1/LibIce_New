// **** Copy files and dicts necessary for the desired ports mesh generation

Info<< "--------------------------------" << endl;
Info<< tab << "Copying files and dictionaries for the '" << lastPortsMeshName << "' generation" << nl << endl;


//- Create the folder
string cmd = "mkdir "+lastPortsMeshName;   
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mkdir "+lastPortsMeshConstantFolder;   
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mkdir "+lastPortsMeshConstantFolder+"/triSurface";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mkdir "+lastPortsMeshSystemFolder;   
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- Copy useful files and dicts
//- --> Prepare the STL file
cmd = "cp constant/triSurface/ports.stl ";
cmd += lastPortsMeshConstantFolder+"/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "ln -sf ../../../../constant/triSurface/ports.stl ";
cmd += lastPortsMeshConstantFolder+"/triSurface/ports.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//- --> Copy what is needed into "system" folder
cmd = "cp -r "+initialCase+"/system/* "+lastPortsMeshSystemFolder;               
systemc(cmd);
cmd = "mv "+lastPortsMeshSystemFolder+"/functionObjects ";
cmd += lastPortsMeshSystemFolder+"/decomposeParDict ";
cmd += lastPortsMeshSystemFolder+"/fvSchemes ";
cmd += lastPortsMeshSystemFolder+"/fvSolution ";
cmd += lastPortsMeshSystemFolder+"/meshControl ";
cmd += lastPortsMeshSystemFolder+"/numberOfProcessors ";
cmd += lastPortsMeshName;
systemc(cmd);
cmd = "rm -rf "+lastPortsMeshSystemFolder+"/*";
systemc(cmd);
cmd = "mv "+lastPortsMeshName+"/functionObjects ";
cmd += lastPortsMeshName+"/decomposeParDict ";
cmd += lastPortsMeshName+"/fvSchemes ";
cmd += lastPortsMeshName+"/fvSolution ";
cmd += lastPortsMeshName+"/meshControl ";
cmd += lastPortsMeshName+"/numberOfProcessors ";
cmd += lastPortsMeshSystemFolder;
systemc(cmd);


//- --> Copy the controlDict from the template
cmd = "cp system/include/controlDictTemplate ";
cmd += lastPortsMeshSystemFolder+"/controlDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy "blockMeshDict" from "system/meshControl" folder for mesh generation
cmd = "ln -sf ../../../system/meshControl/blockMeshDict "+lastPortsMeshSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the "surfaceFeaturesDict" for mesh control
cmd = "ln -sf ../../../system/include/surfaceFeaturesDict "+lastPortsMeshSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the detected snappyHexMeshDict
cmd = "cp "+pathForSnappyDicts+lastSnappyDictForPorts+" ";
cmd += lastPortsMeshSystemFolder+"/snappyHexMeshDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);


