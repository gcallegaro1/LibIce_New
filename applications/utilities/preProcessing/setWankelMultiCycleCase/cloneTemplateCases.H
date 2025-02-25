dictionary createCase(engineSetup.subDict("createCase"));

word fullGeometryCaseName(createCase.lookup("fullGeometryCaseName"));
wordList singleChamberCaseNames(createCase.lookup("singleChamberCaseNames"));

if(createNewCases)
{

    word fullGeometryTemplateCaseName(createCase.lookup("fullGeometryTemplateCaseName"));
    word singleChamberTemplateCaseName(createCase.lookup("singleChamberTemplateCaseName"));

    if(singleChamberCaseNames.size() != 3)
    {
        FatalErrorIn("Single chamber cases must be 3") << abort(FatalError);
    }

    if(removeCases)
    {
        
        if(!setOnlySingleChambers)
        {
            string removeFullCase = "rm -rf  " + fullGeometryCaseName;
            runCommand(removeFullCase, test);
        }
        
        for(label i = 0; i < 3; i++)
        {
            string removeChamberCase = "rm -rf  " + singleChamberCaseNames[i];
            runCommand(removeChamberCase, test);

        }
    }


    if(!setOnlySingleChambers)
    {
        bool caseDirExits = dirExist(fullGeometryCaseName);
        if(!test &&  caseDirExits)
        {
            FatalError << "Case directory " << fullGeometryCaseName << " already exists, remove it before creating a new case" << abort(FatalError) << endl;
        }
        string cloneFullCase = "foamCloneCase " + fullGeometryTemplateCaseName + " " + fullGeometryCaseName;
        runCommand(cloneFullCase, test);
    }


    for(label i = 0; i < 3; i++)
    {

        bool caseDirExits = dirExist(singleChamberCaseNames[i]);
        if(!test && caseDirExits)
        {
            FatalError << "Case directory " << singleChamberCaseNames[i] << " already exists, remove it before creating a new case" << abort(FatalError) << endl;
        }

        string cloneRotorCase = "foamCloneCase " + singleChamberTemplateCaseName + " " + singleChamberCaseNames[i];
        runCommand(cloneRotorCase, test);

    }

}
