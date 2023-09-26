// **** Copy files and dicts necessary for the desired PORTS mesh test

Info<< "--------------------------------" << endl;
Info<< "    Copying files and dictionaries for the portsMesh test" << endl;

//- Define constant and system folders of last valid portsMesh
string lastPortsMeshConstantFolder = lastPortsMeshName+"/constant";
string lastPortsMeshSystemFolder = lastPortsMeshName+"/system";
    
    
    
    
//- Create the folder
cmd = "mkdir "+lastPortsMeshName;              
systemc(cmd,debug,writeOnlyCommands);

cmd = "mkdir "+lastPortsMeshConstantFolder;   
systemc(cmd,debug,writeOnlyCommands);

cmd = "mkdir "+lastPortsMeshConstantFolder+"/triSurface";
systemc(cmd,debug,writeOnlyCommands);

cmd = "mkdir "+lastPortsMeshSystemFolder;   
systemc(cmd,debug,writeOnlyCommands);




//- Copy useful files and dicts
//- --> Prepare the STL file
cmd = "cp constant/triSurface/ports.stl ";
cmd += lastPortsMeshConstantFolder+"/triSurface/geometry.stl";
systemc(cmd,debug,writeOnlyCommands);

cmd = "ln -s ../../../constant/triSurface/ports.stl ";
cmd += lastPortsMeshConstantFolder+"/triSurface/ports.stl";
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy what is needed into "system" folder
cmd = "cp -r "+initialCase+"/system/* "+lastPortsMeshSystemFolder;               
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+lastPortsMeshSystemFolder+"/controlDict ";
cmd += lastPortsMeshSystemFolder+"/decomposeParDict ";
cmd += lastPortsMeshSystemFolder+"/fvSchemes ";
cmd += lastPortsMeshSystemFolder+"/fvSolution ";
cmd += lastPortsMeshName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+lastPortsMeshSystemFolder+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+lastPortsMeshName+"/controlDict ";
cmd += lastPortsMeshName+"/decomposeParDict ";
cmd += lastPortsMeshName+"/fvSchemes ";
cmd += lastPortsMeshName+"/fvSolution ";
cmd += lastPortsMeshSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "blockMeshDict" from "baseMesh/system" folder for mesh generation
cmd = "cp -r baseMesh/system/blockMeshDict "+lastPortsMeshSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "system/meshControl" folder and "system/numberOfProcessors" dictionary
cmd = "cp -r system/meshControl "+lastPortsMeshSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "cp -r system/numberOfProcessors "+lastPortsMeshSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy the detected "snappyHexMeshDict"  for mesh control
cmd = "cp "+pathForSnappyDicts+lastSnappyDictForPorts+" ";
cmd += lastPortsMeshSystemFolder+"/snappyHexMeshDict";
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy the "surfaceFeaturesDict" for mesh control
cmd = "cp baseMesh/system/surfaceFeaturesDict "+lastPortsMeshSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


Info<< "--------------------------------" << endl;

