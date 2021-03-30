if (createMeshByScript)
{
    word createMeshScript = engineControlDict.lookup("createMeshScript");

    cmd = "./baseMesh/"+createMeshScript;
    if (exPhase)
    {
        cmd += " exPhase";
    }
    else if(inPhase)
    {
        cmd += " inPhase";
    }
    else if(overPhase)
    {
        cmd += " overPhase";
    }
    else if(noOverPhase)
    {
        cmd += " noOverPhase";
    }
    else
    {
        cmd += " compPhase";
    }
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

}
else
{
    cmd = "rm -f baseMesh/constant/polyMesh/*Level #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    cmd = "blockMesh -case baseMesh #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    //cmd = "surfaceFeatureExtract -case baseMesh  #"+angle;
    cmd = "surfaceFeatures -case baseMesh  #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    cmd = "cp baseMesh/system/snappyDict/snappyDict_"
        + word(enginePhaseName[currentPhase]);
    cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

}
/*  // Performs first meshing stage: castellatedMesh
// run in serial due to procBoundary problems...
cmd = "snappyHexMesh -case baseMesh ";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/snappyDict/snappyDict_morphingPhase";
cmd += " baseMesh/system/snappyHexMeshDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);
*/
if(parallelRun)
{
    cmd = "decomposePar -case baseMesh  #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

/*
    cmd = mpiExec + " -np ";
    cmd += Foam::name(np);
    cmd += " ";
    cmd += snappyExec + " -parallel -overwrite ";
    cmd += " -case baseMesh   #"+angle;
*/

    cmd = "foamExec -version " + ofVersionForSnappyHexMesh;
    if(np > 1)
    {
        cmd += " mpirun -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC";
        if(hostFile)
        {
            cmd += " -machinefile " + hostName;
        }
        cmd +=   " -np " + Foam::name(np);
    }

    cmd += " snappyHexMesh";

    if(np > 1)
    {
        cmd += " -parallel";
    }

    cmd += " -overwrite ";
    cmd += " -case baseMesh   #"+angle;

    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    if(meshBlayerInsertion)
    {
        //compPhase meshes have no bLayer over inlet/outlet
        if(!compPhase)
        {
            // changes inlet and outlet patches before bLayer insertion

            cmd = " mpirun -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC ";
            if(hostFile)
            {
                cmd += " -machinefile " + hostName;
            }
            cmd +=  " -np " + Foam::name(np);

            cmd += " changeDictionary -case baseMesh";
            cmd += " -dict system/changeDictionaryDict_bfrLayer";
            cmd += " -parallel  #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }

        if(exPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_exhaust_layer";
            cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(inPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_intake_layer";
            cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(overPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_overlap_layer";
            cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(noOverPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_noOverlap_layer";
            cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_compression_layer";
            cmd += " baseMesh/system/snappyHexMeshDict #"+angle;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }

/*
        // Performs third meshing stage: addLayers
        cmd = mpiExec + " -np ";
        cmd += Foam::name(np);
        cmd += " ";
        cmd += snappyExec + " -parallel -overwrite ";
        cmd += " -case baseMesh";
*/

        cmd = "foamExec -version " + ofVersionForSnappyHexMesh;
        if(np > 1)
        {
            cmd += " mpirun -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC ";
            if(hostFile)
            {
                cmd += " -machinefile " + hostName;
            }
            cmd +=  " -np " + Foam::name(np) ;
        }

        cmd += " snappyHexMesh";
        if(np > 1)
        {
            cmd += " -parallel";
        }
        cmd += " -overwrite ";
        cmd += " -case baseMesh";

        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }

    cmd = "reconstructParMesh -constant -case baseMesh  #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    cmd = "rm -rf baseMesh/processor*  #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
else
{
    // Performs second meshing stage: snap
//    cmd = snappyExec + " -overwrite -case baseMesh #"+angle;


        cmd = "foamExec -version " + ofVersionForSnappyHexMesh;
        if(np > 1)
        {
            cmd += " mpirun -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC ";
            if(hostFile)
            {
                cmd += " -machinefile " + hostName;
            }
            cmd +=   " -np " + Foam::name(np);
        }

        cmd += " snappyHexMesh";
        if(np > 1)
        {
            cmd += " -parallel";
        }
        cmd += " -overwrite ";
        cmd += " -case baseMesh #"+angle;


    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    if(meshBlayerInsertion)
    {
        // if(!compPhase)
        //   {
        //   // changes inlet and outlet patches before bLayer insertion
        //   cmd = "changeDictionary -case baseMesh";
        //   cmd += " -dict systemc/changeDictionaryDict_bfrLayer";
        //   Info << "cmd = " << cmd << endl;
        //   systemc(cmd);
        //   }

        if(exPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_exhaust_layer";
            cmd += " baseMesh/system/snappyHexMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(inPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_intake_layer";
            cmd += " baseMesh/system/snappyHexMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(overPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_overlap_layer";
            cmd += " baseMesh/system/snappyHexMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else if(noOverPhase)
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_noOverlap_layer";
            cmd += " baseMesh/system/snappyHexMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else
        {
            cmd = "cp baseMesh/system/snappyDict/snappyDict_compression_layer";
            cmd += " baseMesh/system/snappyHexMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }

        // Performs third meshing stage: addLayers
//        cmd = snappyExec + " -overwrite -case baseMesh";

        cmd = "foamExec -version " + ofVersionForSnappyHexMesh;

        cmd += " snappyHexMesh";
        cmd += "  -overwrite ";
        cmd += " -case baseMesh";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
}

// monto: renumber
cmd = "renumberMesh -overwrite -case baseMesh";
cmd += " #" + angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
// end

if((currentPhase != COMPRESSION) || ((currentPhase == COMPRESSION) && compressionChangeDict))
{
    cmd = "changeDictionary -case baseMesh -constant";
    cmd += " -dict system/changeDict/changeDictionaryDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

cmd = "topoSet -case baseMesh ";
cmd += " -dict system/topoDict/topoSetDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "createPatch -overwrite -case baseMesh";
cmd += " -dict system/createDict/createPatchDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;

Info << "cmd = " << cmd << endl;
systemc(cmd);


// monto: do we need baffles?
// // proper createBafflesDict depends on current enginePhase
// if(exPhase)
// {
//     cmd = "createBaffles -overwrite -case baseMesh";
//     cmd += " -dict system/createBafflesDict_exhaust";
//     Info << "cmd = " << cmd << endl;
//     systemc(cmd);
// }
// else if(inPhase)
// {
//     cmd = "createBaffles -overwrite -case baseMesh";
//     cmd += " -dict system/createBafflesDict_intake";
//     Info << "cmd = " << cmd << endl;
//     systemc(cmd);
// }
// else if(compPhase)
// {
//     cmd = "createBaffles -overwrite -case baseMesh";
//     cmd += " -dict system/createBafflesDict_comp";
//     Info << "cmd = " << cmd << endl;
//     systemc(cmd);
// }


cmd = "cp -r baseMesh/constant/polyMesh ";
cmd += " case"+angle;
cmd += "/constant/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv case"+angle+"/0 "+" case"+angle+"/"+angleTime;
Info << "cmd = " << cmd << endl;

if(systemc(cmd) != 0)
{
    Info << "Error " << endl;
    Info << "0 folder has not been found" << endl;
    return 1;
}

// Copy mesh generation files in the newly created crank angle case
cmd = "cp baseMesh/constant/polyMesh/blockMeshDict ";
cmd += "case"+angle+"/constant/polyMesh/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/surfaceFeatureExtractDict ";
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/snappyHexMeshDict ";
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/changeDict/changeDictionaryDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv case"+angle+"/system/changeDictionaryDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/changeDictionaryDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/createDict/createPatchDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv case"+angle+"/system/createPatchDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/createPatchDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/topoDict/topoSetDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv case"+angle+"/system/topoSetDict_"
    + word(enginePhaseName[currentPhase]);
cmd += " case"+angle+"/system/topoSetDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);

//////////////////////////////////////////////////////////////////////

cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_uniform_"
    + word(enginePhaseName[currentPhase]);

cmd += " case"+angle+"/constant/dynamicMeshDict";
Info << "cmd = " << cmd << endl;
system(cmd);

cmd = "makeEngineMesh -case case"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
