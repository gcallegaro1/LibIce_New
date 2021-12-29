    Switch purgeLogFiles(false);
    
    if(engineSetup.found("purgeLogFiles"))
    {
        purgeLogFiles = Switch(engineSetup.lookup("purgeLogFiles"));
    }

    Switch createNewCase(engineSetup.lookup("createNewCase"));

    dictionary createCaseDict(engineSetup.subDict("createCase"));
    word caseName(createCaseDict.lookup("caseName"));


    if(removeCases)
    {

        Info << "removing case directory " << caseName << endl;

        string removeCase = "rm -rf " + caseName;
        label iRun0 = runCommand(removeCase, test);

/*
        Info << "removing mesh-motion directory " << "meshMotionFor" + caseName << endl;

        string removeMeshMotionCase = "rm -rf meshMotionFor" + caseName;
        label iRun1 = runCommand(removeMeshMotionCase, test);
*/
    }

    bool caseDirExits = dirExist(caseName);

    if(caseDirExits && createNewCase)
    {
        FatalError << "Case directory " << caseName << " already exists, remove it before creating a new case" << abort(FatalError) << endl;
    }
    else if(!caseDirExits && createNewCase)
    {
        Info << "Case directory " << caseName << " does not exist" << endl;
        Info << "Creating new case directory " << caseName << endl;

        string createCaseDir = "mkdir " + caseName;
        label iRun0 = runCommand(createCaseDir, test);

        if(iRun0 != 0)
        {
            Info << "Error running\n" << createCaseDir << "\nAborted" << endl;
            return 1;
        }
    }
    else if(!caseDirExits && !createNewCase)
    {
        FatalError << "Specified not to create the case, but case directory does not exist" << abort(FatalError) << endl;
    }
    else
    {
        Info << "Case directory is " << caseName << endl;
    }

    if(createNewCase)
    {
        fileName fileTemplatePath(createCaseDict.lookup("templateCasePath"));
        Info << "fileTemplatePath = " << fileTemplatePath << endl;

        string copyConstant = "cp -r " + fileTemplatePath + "/constant " + caseName;
        label iRun0 = runCommand(copyConstant, test);

        string copySystem = "cp -r " + fileTemplatePath + "/system " + caseName;
        label iRun1 = runCommand(copySystem, test);
    }

    scalar IVC(readScalar(createCaseDict.lookup("IVC")));
