// **** Create the TEST MESH

Info<< "--------------------------------" << endl;
Info<< "    Running blockMesh utility to create the background mesh" << endl;
Info<< "--------------------------------" << endl;

//- Run blockMesh
cmd = "blockMesh -case "+lastPortsMeshName;
cmd += " > "+lastPortsMeshName+"/blockMesh.log";
systemc(cmd,debug,writeOnlyCommands);




Info<< "--------------------------------" << endl;
Info<< "    Running surfaceFeatures utility to identify sharp edges" << endl;
Info<< "--------------------------------" << endl;

//- Run surfaceFeatures
cmd = "surfaceFeatures -case "+lastPortsMeshName;
cmd += " > "+lastPortsMeshName+"/surfaceFeatures.log";
systemc(cmd,debug,writeOnlyCommands);




Info<< "--------------------------------" << endl;
Info<< "    Running snappyHexMesh utility to create the mesh" << nl << endl;

Info<< "    ---> Decomposing the case" << nl << endl;

//- Run decomposePar
cmd = "decomposePar -case "+lastPortsMeshName;
cmd += " > "+lastPortsMeshName+"/snappyHexMesh.decomposePar.log";
systemc(cmd,debug,writeOnlyCommands);


Info<< "    ---> Creating the mesh" << nl << endl;

//- Run snappyHexMesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;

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

cmd += " -case "+lastPortsMeshName;
cmd += " > "+lastPortsMeshName+"/snappyHexMesh.snappy.log";
systemc(cmd,debug,writeOnlyCommands);


Info<< "    ---> Reconstructing the mesh" << nl << endl;
    
//- Reconstruct the mesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;
cmd += " reconstructParMesh -case "+lastPortsMeshName;
cmd += " > "+lastPortsMeshName+"/snappyHexMesh.reconstructParMesh.log";
systemc(cmd,debug,writeOnlyCommands);

Info<< "    ---> Cleaning processors folders" << endl;
//- Clean processors folders
cmd = "rm -rf "+lastPortsMeshName+"/processor*";
systemc(cmd,debug,writeOnlyCommands);

 
Info<< "--------------------------------" << endl;
