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

    cmd = "surfaceFeatures -case baseMesh  #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);


    string currPhaseName = word(enginePhaseName[currentPhase]);
    
    if(gasInjection && injectorMeshes && injPhase)
    {
        currPhaseName = currPhaseNameWithInjection;
    }
    
    bool debug = false; //REMOVE when embedded as terminal entry to the utility
    bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility  
    
    word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/";
    const char *pathForSnappyDictsChar = "system/meshControl/snappyHexMeshDict/";
    
    //- Read user-defined "snappyHexMeshDict", if available inside "system/meshControl/snappyHexMeshDict/" folder
    #include "readUserSnappyDicts.H"
    
    if((lastSnappyTime > 0.0) || (gasInjection && injectorMeshes && injPhase))
    {
        cmd = "cp system/meshControl/snappyHexMeshDict/"+userDefSnappyDict;
    
    }
    else
    {
        cmd = "cp baseMesh/system/snappyDict/"+userDefSnappyDict;        
    }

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
        
        if(!(ofPrefixForSnappyHexMesh == "none"))
        {
            cmd += " -prefix "+ofPrefixForSnappyHexMesh;
        }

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
        
        if(!(ofPrefixForSnappyHexMesh == "none"))
        {
            cmd += " -prefix "+ofPrefixForSnappyHexMesh;
        }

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
        
        if(!(ofPrefixForSnappyHexMesh == "none"))
        {
            cmd += " -prefix "+ofPrefixForSnappyHexMesh;
        }

        cmd += " snappyHexMesh";
        cmd += "  -overwrite ";
        cmd += " -case baseMesh";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
}

//- Merge portsMesh to main engine mesh
if(ports)
{
    cmd = "mergeMeshes baseMesh";
    cmd += " "+lastPortsMeshName+" -overwrite #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}


if((currentPhase == COMPRESSION) && wedgeMesh)
{
    //- Run extrudeMesh
    cmd = "extrudeMesh -case baseMesh #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}


// monto: renumber
cmd = "renumberMesh -overwrite -case baseMesh";
cmd += " #" + angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
// end

if((currentPhase != COMPRESSION) || ((currentPhase == COMPRESSION) && compressionChangeDict))
{
/* //OLD VERSION
    cmd = "changeDictionary -case baseMesh -constant";
    cmd += " -dict system/changeDict/changeDictionaryDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
*/    
//NEW VERSION ------>

    //- To be done always in case of injection, 
    //  also if the mesh is not generated specifically for the injection process.
    if(gasInjection && injPhase)
    {
        //- Create soft link to "baseMesh/system/changeDict" folder of "changeDictionaryDict_enginePhaseInjection" dictionary
        cmd = "ln -s ../../../system/meshControl/changeDictionaryDict/changeDictionaryDict_"+currPhaseNameWithInjection+" ";
        cmd += "baseMesh/system/changeDict/changeDictionaryDict_"+currPhaseNameWithInjection;
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }

    cmd = "cp baseMesh/system/changeDict/changeDictionaryDict_";
    if(gasInjection && injPhase)
    {
        cmd += currPhaseNameWithInjection;
    }
    else
    {
        cmd += word(enginePhaseName[currentPhase]);
    }
    cmd += " baseMesh/system/changeDictionaryDict #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    cmd = "changeDictionary -case baseMesh -constant";
    cmd += " -dict system/changeDictionaryDict #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
//NEW VERSION <------   
}


/* //OLD VERSION
cmd = "topoSet -case baseMesh ";
cmd += " -dict system/topoDict/topoSetDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
*/
//NEW VERSION ------>
if(intakePorts || ports)
{
    if(gasInjection && injectorMeshes && injPhase)
    {
        //- Create soft link to "baseMesh/system/topoDict/ports" folder of "topoSetDict_enginePhaseInjection" dictionary
        cmd = "ln -s ../../../system/include/topoSetDict/ports/topoSetDict_"+currPhaseNameWithInjection+" ";
        cmd += "baseMesh/system/topoDict/ports/topoSetDict_"+currPhaseNameWithInjection;
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
    
    cmd = "cp baseMesh/system/topoDict/ports/topoSetDict_";
    if(gasInjection && injectorMeshes && injPhase)
    {
        cmd += currPhaseNameWithInjection;
    }
    else
    {
        cmd += word(enginePhaseName[currentPhase]);
    }
    cmd += " baseMesh/system/topoSetDict #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
else
{
    if(gasInjection && injectorMeshes && injPhase)
    {
        //- Create soft link to "baseMesh/system/topoDict" folder of "topoSetDict_enginePhaseInjection" dictionary
        cmd = "ln -s ../../../system/include/topoSetDict/topoSetDict_"+currPhaseNameWithInjection+" ";
        cmd += "baseMesh/system/topoDict/topoSetDict_"+currPhaseNameWithInjection;
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
    
    cmd = "cp baseMesh/system/topoDict/topoSetDict_";
    if(gasInjection && injectorMeshes && injPhase)
    {
        cmd += currPhaseNameWithInjection;
    }
    else
    {
        cmd += word(enginePhaseName[currentPhase]);
    }
    cmd += " baseMesh/system/topoSetDict #"+angle;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

cmd = "topoSet -case baseMesh ";
cmd += " -dict system/topoSetDict #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
//NEW VERSION <------  


/* //OLD VERSION
cmd = "createPatch -overwrite -case baseMesh";
cmd += " -dict system/createDict/createPatchDict_"
    + word(enginePhaseName[currentPhase])  + " #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);
*/
//NEW VERSION ------>

if(gasInjection && injectorMeshes && injPhase)
{
    //- Create soft link to "baseMesh/system/createDict" folder of "createPatchDict_enginePhaseInjection" dictionary
    cmd = "ln -s ../../../system/meshControl/createPatchDict/createPatchDict_"+currPhaseNameWithInjection+" ";
    cmd += "baseMesh/system/createDict/createPatchDict_"+currPhaseNameWithInjection;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
    
cmd = "cp baseMesh/system/createDict/createPatchDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " baseMesh/system/createPatchDict #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "createPatch -overwrite -case baseMesh ";
cmd += " -dict system/createPatchDict #"+angle;
Info << "cmd = " << cmd << endl;
systemc(cmd);


if(createBafflesBeforeMeshMotion)
{                
    if(intakePorts)
    {
        //Create baffles only during intake and overlap, because intakePorts only are present
        if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
        {
            #include "createBafflesBefore.H"
        }          
    }
    else if(ports)
    {               
        //Create baffles only during user-defined phases
        bool activePort = false;
        word currPhaseName = word(enginePhaseName[currentPhase]);
        
        forAll(portsActivePhases, phaseI)
        {
            word userDefPhase = portsActivePhases[phaseI];
            if(userDefPhase == currPhaseName)
            {
                activePort = true;
                Info << "---> Ports are ACTIVE during " << userDefPhase << endl;
                break;
            }
        }
        
        if(activePort)
        {
            #include "createBafflesBefore.H"
        }   
        else
        {
            Info << "--> Ports are NOT ACTIVE during " << currPhaseName << endl;
        }    
    }
    else
    {
        // Do nothing
    }
}
//NEW VERSION <------  
 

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


// Copy mesh generation files in the newly created crank angle case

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

cmd = "cp baseMesh/system/blockMeshDict ";              //FOR NOW --> copy only the link, because the blockMeshDict is common for all meshes
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "cp baseMesh/system/surfaceFeaturesDict ";        //FOR NOW --> it must be kept in baseMesh/system and only copied
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv baseMesh/system/snappyHexMeshDict ";          //No need of still keeping snappyHexMeshDict inside baseMesh/system folder
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv baseMesh/system/changeDictionaryDict ";       //No need of still keeping changeDictionaryDict inside baseMesh/system folder
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv baseMesh/system/createPatchDict ";            //No need of still keeping createPatchDict inside baseMesh/system folder
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

cmd = "mv baseMesh/system/topoSetDict ";                //No need of still keeping topoSetDict inside baseMesh/system folder
cmd += "case"+angle+"/system/.";
Info << "cmd = " << cmd << endl;
systemc(cmd);

if(wedgeMesh)
{
    cmd = "cp baseMesh/system/extrudeMeshDict ";        //FOR NOW --> copy only the link, because the extrudeMeshDict is common for all meshes
    cmd += "case"+angle+"/system/.";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

//////////////////////////////////////////////////////////////////////
