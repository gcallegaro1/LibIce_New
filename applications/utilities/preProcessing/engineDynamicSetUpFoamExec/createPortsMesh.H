// * * Create the mesh of the ports

//- Define constant and system folders of last valid portsMesh
string lastPortsMeshConstantFolder = lastPortsMeshName+"/constant";
string lastPortsMeshSystemFolder = lastPortsMeshName+"/system";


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


//- Create the mesh of the ports inside "baseMesh"
//- --> Prepare the STL file
cmd = "cp baseMesh/constant/triSurface/ports.stl ";
cmd += "baseMesh/constant/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "ln -s ../../../constant/triSurface/ports.stl ";
cmd += lastPortsMeshConstantFolder+"/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);
    
//- --> Clean baseMesh folder from previous mesh generation
cmd = "rm -rf baseMesh/constant/polyMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//- --> Run blockMesh utility
cmd = "blockMesh -case baseMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//- --> Run surfaceFeatures utility
cmd = "surfaceFeatures -case baseMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//- --> Copy the detected snappyHexMeshDict
cmd = "cp "+pathForSnappyDicts+lastSnappyDictForPorts;
cmd += " baseMesh/system/snappyHexMeshDict #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< "--------------------------------" << endl;
Info<< "    Running snappyHexMesh utility to create the mesh" << nl << endl;

Info<< "    ---> Decomposing the case" << nl << endl;

//- Run decomposePar
cmd = "decomposePar -case baseMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< "    ---> Creating the mesh" << nl << endl;

//- Run snappyHexMesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;

if(!(ofPrefixForSnappyHexMesh == "none"))
{
    cmd += " -prefix "+ofPrefixForSnappyHexMesh;
}

if(np > 1)
{
    cmd += " mpirun -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC";
    
    if(hostFile)
    {
        cmd += " -machinefile " + hostName;
    }
    
    cmd += " -np " + Foam::name(np);
}

cmd += " snappyHexMesh";

if(np > 1)
{
    cmd += " -parallel";
}

cmd += " -overwrite";
cmd += " -case baseMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< "    ---> Reconstructing the mesh" << nl << endl;
    
//- Reconstruct the mesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;

if(!(ofPrefixForSnappyHexMesh == "none"))
{
    cmd += " -prefix "+ofPrefixForSnappyHexMesh;
}

cmd += " reconstructParMesh -constant -case baseMesh #portsMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);

Info<< "    ---> Cleaning processors folders" << endl;
//- Clean processors folders
cmd = "rm -rf baseMesh/processor*";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- Store the created mesh and the useful dicitonary into the dedicated portsMesh folder
//- --> Copy the mesh into "system" folder
cmd = "cp -r baseMesh/constant/polyMesh "+lastPortsMeshConstantFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy what is needed into "system" folder
cmd = "cp -r "+initialCase+"/system/* "+lastPortsMeshSystemFolder;               
systemc(cmd);
cmd = "mv "+lastPortsMeshSystemFolder+"/controlDict ";
cmd += lastPortsMeshSystemFolder+"/decomposeParDict ";
cmd += lastPortsMeshSystemFolder+"/fvSchemes ";
cmd += lastPortsMeshSystemFolder+"/fvSolution ";
cmd += lastPortsMeshSystemFolder+"/meshControl ";
cmd += lastPortsMeshSystemFolder+"/numberOfProcessors ";
cmd += lastPortsMeshName;
systemc(cmd);
cmd = "rm -rf "+lastPortsMeshSystemFolder+"/*";
systemc(cmd);
cmd = "mv "+lastPortsMeshName+"/controlDict ";
cmd += lastPortsMeshName+"/decomposeParDict ";
cmd += lastPortsMeshName+"/fvSchemes ";
cmd += lastPortsMeshName+"/fvSolution ";
cmd += lastPortsMeshName+"/meshControl ";
cmd += lastPortsMeshName+"/numberOfProcessors ";
cmd += lastPortsMeshSystemFolder;
systemc(cmd);


//- --> Copy "blockMeshDict" from "baseMesh/system" folder for mesh generation
cmd = "cp -r baseMesh/system/blockMeshDict "+lastPortsMeshSystemFolder;
systemc(cmd);


//- --> Transfer the "snappyHexMeshDict" used inside baseMesh
cmd = "mv baseMesh/system/snappyHexMeshDict "+lastPortsMeshSystemFolder;
systemc(cmd);


//- --> Copy the "surfaceFeaturesDict" for mesh control
cmd = "cp baseMesh/system/surfaceFeaturesDict "+lastPortsMeshSystemFolder;
systemc(cmd);

Info<< "--------------------------------" << endl;
   
   
    
    







