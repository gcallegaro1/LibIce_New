// **** Create all STL files for the desired mesh

{
    Info << "--------------------------------" << endl;
    Info<< tab << "Checking if engine STL file need to be created " << nl << endl;

    // **** 0) Identify which valve types need to be kept open/closed

    DynamicList<word> openValveTypesNames(0);
    DynamicList<word> closedValveTypesNames(0);

    // -- a) Intake/exhaust valves
    switch (currentPhase)
    {
        case INTAKE:
            {
                openValveTypesNames.append("intake");
                closedValveTypesNames.append("exhaust");
                break;
            }
        case EXHAUST:
            {
                openValveTypesNames.append("exhaust");
                closedValveTypesNames.append("intake");
                break;
            }
        case OVERLAP:
            {
                openValveTypesNames.append("intake");
                openValveTypesNames.append("exhaust");
                break;
            }
        case NO_OVERLAP:
            {
                closedValveTypesNames.append("intake");
                closedValveTypesNames.append("exhaust");
                break;
            }
        case COMPRESSION:
            {
                closedValveTypesNames.append("intake");
                closedValveTypesNames.append("exhaust");
                break;
            }
        default:
            FatalErrorIn("engineDynamicMesh/createSTL.H") << endl
                << "Not defined engine phase!" << endl
                << exit(FatalError);
    }

    // -- b) Gas injectors
    if(gasInjection && injectorMeshes && injPhase)
    {
        openValveTypesNames.append("injector");
    }
    else
    {
        closedValveTypesNames.append("injector");
    }

    label openValveTypesNumb = openValveTypesNames.size(); 
    label closedValveTypesNumb = closedValveTypesNames.size();



    //- Create command strings for valve types
    //  that need to be kept open/closed
    word openValveTypesString = "'(";
    word closedValveTypesString = "'(";

    forAll(openValveTypesNames, valveTypeI)
    {
        openValveTypesString += openValveTypesNames[valveTypeI];
        
        if(valveTypeI < (openValveTypesNumb-1))
        {
            openValveTypesString += " ";
        }
    }

    forAll(closedValveTypesNames, valveTypeI)
    {
        closedValveTypesString += closedValveTypesNames[valveTypeI];
        
        if(valveTypeI < (closedValveTypesNumb-1))
        {
            closedValveTypesString += " ";
        }
    }

    openValveTypesString += ")'";
    closedValveTypesString += ")'";
        
    
    
    // **** 1) engine STL file
    
        
    /* //<------- DEPRECATED entries - TO BE REMOVED!!
    //- Check if new/old createEngineSTLDict are identical (if under meshTest condition)

    bool identicalCreateEngineSTLDicts = false;

    if(meshTest && STLFileExists)
    {
        //- Check if "createEngineSTLDict_meshTest" file exists
        word fileNewPath = caseSystemFolder+"/createEngineSTLDict_meshTest";
        word fileOldPath = caseName+"Backup/system/createEngineSTLDict_meshTest";
        word basicFolderPath = caseName+"Backup";  

        identicalCreateEngineSTLDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, true);
    }
    *///<------- DEPRECATED entries - TO BE REMOVED!!


    //- Check if STL file needs to be created (if standard conditions, it will be always created)
    //if(identicalCreateEngineSTLDicts) //<------- DEPRECATED entries - TO BE REMOVED!!
    if(meshTest && STLFileExists)
    {
        Info << "---> The engine STL file at " << angleTime << " [CAD] is already available from previous mesh test!" << endl;
        
        //- Move the old crankAngle_XXX.stl file to caseName
        cmd = "mv "+caseName+"Backup/constant/triSurface/crankAngle_"+angle+".stl ";
        cmd += caseConstantFolder+"/triSurface";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        
        //- Move the old geometry.stl file to caseName
        cmd = "mv "+caseName+"Backup/constant/triSurface/geometry.stl ";
        cmd += caseConstantFolder+"/triSurface";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        
        /* //<------- DEPRECATED entries - TO BE REMOVED!!
        //- Clean caseNameBackup folder
        cmd = "rm -rf "+caseName+"Backup";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        *///<------- DEPRECATED entries - TO BE REMOVED!!
    }
    else
    {
        Info << "---> Creating the engine STL file at " << angleTime << " [CAD]" << endl;

        /* //<------- DEPRECATED entries - TO BE REMOVED!!
        //- Run createEngineSTL
        cmd = "createEngineSTL -case "+caseName;
        if(meshTest)
        {
            cmd += " -dict system/createEngineSTLDict_meshTest";
        }
        else
        {
            cmd += " -dict system/createEngineSTLDict";
        }
        cmd += " > "+caseName+"/createEngineSTL.log";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        *///<------- DEPRECATED entries - TO BE REMOVED!!
        
 
        
        //- Run moveEngineSTL
        cmd = "moveEngineSTL -case "+caseName;
        cmd += " -crankAngle "+angleTime;
        cmd += " -cycleDuration "+Foam::name(engineCycles.cycleDuration());
        
        if(openValveTypesNumb > 0)
        {
            cmd += " -keepOpenValveTypes "+openValveTypesString;
        }
        
        if(closedValveTypesNumb > 0)
        {
            cmd += " -keepClosedValveTypes "+closedValveTypesString;
        }
        
        //-- Input STL file
        cmd += " constant/triSurface/"+engineSTLName+".stl";
        
        //-- Output STL file
        cmd += " "+caseConstantFolder+"/triSurface/crankAngle_"+angle+".stl";
        
        cmd += " > "+caseName+"/moveEngineSTL.log";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }


    //- Prepare the STL file "standard" name for next mesh generation

    cmd = "ln -sf crankAngle_"+angle+".stl ";
    cmd += caseConstantFolder+"/triSurface/geometry.stl";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);




    // **** 2) all STL files for mesh refinements

    Info << "--------------------------------" << endl;
    Info<< tab << "Checking if STL files for mesh refinements need to be created " << nl << endl;
    
    //- Check if all STL files need to be created (if standard conditions, they will be always created)
    if(meshTest && STLFileExists)
    {
        forAll(oldSTLMeshRefFileNameList, fileI)
        {
            word STLNameI = oldSTLMeshRefFileNameList[fileI];
            
            Info << "---> The STL file called '" << STLNameI
                 << "' used for mesh refinements at " << angleTime 
                 << " [CAD] is already available from previous mesh test!" << endl;
            
            //- Move the old STLNameI.stl file to caseName
            cmd = "mv "+caseName+"Backup/constant/triSurface/"+STLNameI+" ";
            cmd += caseConstantFolder+"/triSurface";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
    }


    Info << "---> Creating all STL files for mesh refinements at " << angleTime << " [CAD]" << endl;

    //- Run moveEngineSurfRefSTL
    cmd = "moveEngineSurfRefSTL -case "+caseName;
    cmd += " -crankAngle "+angleTime;
    cmd += " -cycleDuration "+Foam::name(engineCycles.cycleDuration());
    
    //- Avoid STL manipulation of files that already exist inside
    //  target path
    if(meshTest && STLFileExists)
    {
        cmd += " -avoidMotionIfTargetExists";
    }
    
    if(openValveTypesNumb > 0)
    {
        cmd += " -keepOpenValveTypes "+openValveTypesString;
    }
    
    if(closedValveTypesNumb > 0)
    {
        cmd += " -keepClosedValveTypes "+closedValveTypesString;
    }
    
    //-- Input folder for all STL files
    cmd += " constant/triSurface";
    
    //-- Output folder for all STL files
    cmd += " "+caseConstantFolder+"/triSurface";
    
    cmd += " > "+caseName+"/moveEngineSurfRefSTL.log";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    
    
    // **** 3) Remove backup folder, in case it was created
    
    if(meshTest && STLFileExists)
    {
        //- Clean caseNameBackup folder
        cmd = "rm -rf "+caseName+"Backup";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }

}
