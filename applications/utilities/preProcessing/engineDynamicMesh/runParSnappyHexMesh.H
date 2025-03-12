// **** Run snappyHexMesh
Info<< "---> Running snappyHexMesh utility to create the mesh" << endl;

Info<< tab << "---> Decomposing the case" << endl;

//- Run decomposePar
cmd = "decomposePar -case "+caseName;
cmd += " > "+caseName+"/snappyHexMesh.decomposePar.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< tab << "---> Creating the mesh" << endl;

//- Run snappyHexMesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;

if(!(ofPrefixForSnappyHexMesh == "none"))
{
    cmd += " -prefix "+ofPrefixForSnappyHexMesh;
}

if(np > 1)
{
    cmd += " mpirun";

    if(!(userOptionForMpirun == "none"))
    {
        cmd += " "+userOptionForMpirun;
    }
    
    cmd += " -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC";
    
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

if(!meshTest)
{
    //- Do not overwrite ONLY if under mesh testing
    cmd += " -overwrite";
}
cmd += " -case "+caseName;
cmd += " > "+caseName+"/snappyHexMesh.snappy.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< tab << "---> Reconstructing the mesh" << endl;
    
//- Reconstruct the mesh
cmd = "foamExec -version "+ofVersionForSnappyHexMesh;

if(!(ofPrefixForSnappyHexMesh == "none"))
{
    cmd += " -prefix "+ofPrefixForSnappyHexMesh;
}

cmd += " reconstructParMesh";
if(!meshTest)
{
    //- Do not reconstruct mesh inside "constant" folder ONLY if under mesh testing
    cmd += " -constant";
}
cmd += " -case "+caseName;
cmd += " > "+caseName+"/snappyHexMesh.reconstructParMesh.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);

Info<< tab << "---> Cleaning processors folders" << endl;
//- Clean processors folders
cmd = "rm -rf "+caseName+"/processor*";
Info << "cmd = " << cmd << endl;
systemc(cmd);
