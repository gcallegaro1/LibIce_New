// **** MODIFY!! <------

Info<< "--------------------------------" << endl;
Info<< tab << "Syncronizing files and dictionaries in 'constant' and 'system' folders of '" 
           << targetCaseName << "' target case." << nl << endl;
      

// * * * PART 1 --> Define lists for "constant", "constant/include" and "system" folders  * * * * //
          
// * * "constant" folder

//- Define list of files to syncronize inside "constant" folder
//  and their source paths.
DynamicList<word> constantFoldFilesNames(0);
DynamicList<word> constantFoldFilesSourcePaths(0);

//- Define list of prefixes (multiple files) to syncronize inside "constant" folder
//  and their source paths.
DynamicList<word> constantFoldPrefixes(0);
DynamicList<word> constantFoldPrefixesSourcePaths(0);



// * * "constant/include" folder

//- Define list of files to syncronize inside "constant/include" folder
//  and their source paths.
DynamicList<word> constantIncludeFoldFilesNames(0);
DynamicList<word> constantIncludeFoldFilesSourcePaths(0);



// * * "system" folder

//- Define list of files to syncronize inside "system" folder
//  and their source paths.
DynamicList<word> systemFoldFilesNames(0);
DynamicList<word> systemFoldFilesSourcePaths(0);





// * * * PART 2 --> Create lists for "constant", "constant/include" and "system" folders, according to mesh type  * * * * //
           
if(meshNamePrefix == "case")
{
    switch(currDynamicMesh)
    {
        case FvMOTION:
            {
                #include "syncrConstAndSystFvMotionEngineMesh.H"
                break;
            }
        case LAYERING:
            {
                // Write operations to do! <----
                //TO BE IMPLEMENTED
                break;
            }
        default:
            FatalErrorIn("createPostProcFullCycleCase.C") << endl
                << "Not available dynamicMesh approach!" << endl
                << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
                << tab << "'fvMotionEngineMesh' --> mesh deformation" << endl
                << tab << "'pistonLayer' --> layer addition/removal" << endl
                << exit(FatalError);
    }
}
else if
(
    meshNamePrefix == "closedExhaust"
    ||
    meshNamePrefix == "closedIntake"
)
{
    #include "syncrConstAndSystClosedManifoldMesh.H"
}
else
{
    FatalErrorIn("createPostProcFullCycleCase.C") << endl
                << "Not available mesh of type '"
                << meshNamePrefix << "'!" << endl
                << "Only the following mesh types can be handled:" << endl
                << tab << "'case' --> dynamic mesh type" << endl
                << tab << "'closedExhaust' --> closed manifold mesh type" << endl
                << tab << "'closedIntake' --> closed manifold mesh type" << endl
                << exit(FatalError);
}





// * * * PART 3 --> Do operations inside "constant", "constant/include" and "system" folders  * * * * //

// * * Iterate inside "constant" folder and do operations

//- Define bool list of file names previously syncronized inside "constant" folder
List<bool> alreadySyncrConstFiles(constantFoldFilesNames.size(), false);

//- Define bool list of file names previously syncronized inside "constant" folder
List<bool> alreadySyncrConstPrefixes(constantFoldPrefixes.size(), false);


//- Do operations
bool targetConstFoldExists = engineCycles.dirExist(targetCaseConstantFolder);
    
if(!targetConstFoldExists)
{
    //- Create target 'constant' folder
            
    Info<< "--> Create 'constant' folder inside '" << targetCaseName << "' directory! <--" << endl;
        
    word postProcFolderPath = targetCaseConstantFolder;
    
    #include "createPostProcFolder.H"
}
else
{
    //- Target 'constant' exists: detect the names of previously
    //  syncronized files that should need to be updated
    
    Info<< "--> Detect the names of previously syncronized files in 'constant' folder <--" << endl;
    
    //---> a) Detect all files/folders names already syncronized
    
    //- Define dynamic list of detected file names
    word pathForFolderI = targetCaseConstantFolder+"/"; //It must end with "/"
    const char *pathForFolderIChar = (pathForFolderI).c_str();

    //- Define dynamic list of detected file names
    DynamicList<word> fileNamesInFolderI(0);
    
    #include "getFileNamesInFolder.H"
    
    //- Store file names list
    forAll(constantFoldFilesNames, fileI)
    {
        word fileNameToUpdate = constantFoldFilesNames[fileI];
        
        forAll(fileNamesInFolderI, foundFileI)
        {
            word fileNameAlreadyAvail = fileNamesInFolderI[foundFileI];
            
            if(fileNameAlreadyAvail == fileNameToUpdate)
            {
                alreadySyncrConstFiles[fileI] = true;
            }
        }
    }
    
    
    //- Store prefix list
    forAll(constantFoldPrefixes, prefI)
    {
        word prefixToUpdate = constantFoldPrefixes[prefI];
        
        forAll(fileNamesInFolderI, foundFileI)
        {
            word fileNameAlreadyAvail = fileNamesInFolderI[foundFileI];
            std::string stringFileNameAlreadyAvail = fileNameAlreadyAvail;
            
            std::size_t foundPrefix = stringFileNameAlreadyAvail.find(prefixToUpdate);
            
            if(foundPrefix!=std::string::npos)
            {
                alreadySyncrConstPrefixes[prefI] = true;
            }
        }
    }
}


Info<< "--> Syncronize 'constant' folder inside '" << targetCaseName << "' directory! <--" << endl;

//- Syncronize all file names, removing the previously syncronized file names
forAll(alreadySyncrConstFiles, fileI)
{
    bool alreadySyncrFileI = alreadySyncrConstFiles[fileI];
    word fileIName = constantFoldFilesNames[fileI];
    
    //- Remove it, if previosuly syncr
    if(alreadySyncrFileI && force)
    {
        word fileToRemovePath = targetCaseConstantFolder+"/"+fileIName;
        
        #include "removeFile.H"
    }
    
    
    //- Copy new file
    if(!alreadySyncrFileI || force)
    {
        word sourceFilePath = constantFoldFilesSourcePaths[fileI]+"/"+fileIName;
        word toCopyPath = targetCaseConstantFolder;
            
        #include "copyFile.H"
    }
}

//- Syncronize all prefixes, removing the previously syncronized prefixes
forAll(alreadySyncrConstPrefixes, prefixI)
{
    bool alreadySyncrPrefixI = alreadySyncrConstPrefixes[prefixI];
    word fileINamePrefix = constantFoldPrefixes[prefixI];
    
    //- Remove all files, if previosuly syncr
    if(alreadySyncrPrefixI && force)
    {
        word fileToRemovePath = targetCaseConstantFolder+"/"+fileINamePrefix+"*";
        
        #include "removeFile.H"
    }
    
    
    //- Copy new prefixes
    if(!alreadySyncrPrefixI || force)
    {
        word sourceFilePath = constantFoldPrefixesSourcePaths[prefixI]+"/"+fileINamePrefix+"*";
        word toCopyPath = targetCaseConstantFolder;
            
        #include "copyFile.H"
    }
}






// * * Iterate inside "constant/include" folder and do operations

//- Define bool list of file names previously syncronized inside "constant/include" folder
List<bool> alreadySyncrConstIncludeFiles(constantIncludeFoldFilesNames.size(), false);


//- Do operations
word targetCaseConstantIncludeFolder = targetCaseConstantFolder+"/include";
bool targetCaseConstIncludeFolderExists = engineCycles.dirExist(targetCaseConstantIncludeFolder);
    
if(!targetCaseConstIncludeFolderExists)
{
    //- Create target 'constant/include' folder
            
    Info<< "--> Create 'include' folder inside '" << targetCaseConstantFolder << "' directory! <--" << endl;
        
    word postProcFolderPath = targetCaseConstantIncludeFolder;
    
    #include "createPostProcFolder.H"
}
else
{
    //- Target 'include' exists: detect the names of previously
    //  syncronized files that should need to be updated
    
    Info<< "--> Detect the names of previously syncronized files in 'include' folder <--" << endl;
    
    //---> a) Detect all files/folders names already syncronized
    
    //- Define dynamic list of detected file names
    word pathForFolderI = targetCaseConstantIncludeFolder+"/"; //It must end with "/"
    const char *pathForFolderIChar = (pathForFolderI).c_str();

    //- Define dynamic list of detected file names
    DynamicList<word> fileNamesInFolderI(0);
    
    #include "getFileNamesInFolder.H"
    
    //- Store file names list
    forAll(constantIncludeFoldFilesNames, fileI)
    {
        word fileNameToUpdate = constantIncludeFoldFilesNames[fileI];
        
        forAll(fileNamesInFolderI, foundFileI)
        {
            word fileNameAlreadyAvail = fileNamesInFolderI[foundFileI];
            
            if(fileNameAlreadyAvail == fileNameToUpdate)
            {
                alreadySyncrConstIncludeFiles[fileI] = true;
            }
        }
    }
}


Info<< "--> Syncronize 'include' folder inside '" << targetCaseConstantFolder << "' directory! <--" << endl;

//- Syncronize all file names, removing the previously syncronized file names
forAll(alreadySyncrConstIncludeFiles, fileI)
{
    bool alreadySyncrFileI = alreadySyncrConstIncludeFiles[fileI];
    word fileIName = constantIncludeFoldFilesNames[fileI];
    
    //- Remove it, if previosuly syncr
    if(alreadySyncrFileI && force)
    {
        word fileToRemovePath = targetCaseConstantIncludeFolder+"/"+fileIName;
        
        #include "removeFile.H"
    }
    
    
    //- Copy new file
    if(!alreadySyncrFileI || force)
    {
        word sourceFilePath = constantIncludeFoldFilesSourcePaths[fileI]+"/"+fileIName;
        word toCopyPath = targetCaseConstantIncludeFolder;
            
        #include "copyFile.H"
    }
}






// * * Iterate inside "system" folder and do operations

//- Define bool list of file names previously syncronized inside "system" folder
List<bool> alreadySyncrSystFiles(systemFoldFilesNames.size(), false);


//- Do operations
bool targetCaseSystFolderExists = engineCycles.dirExist(targetCaseSystemFolder);
    
if(!targetCaseSystFolderExists)
{
    //- Create target 'system' folder
            
    Info<< "--> Create 'system' folder inside '" << targetCaseName << "' directory! <--" << endl;
        
    word postProcFolderPath = targetCaseSystemFolder;
    
    #include "createPostProcFolder.H"
}
else
{
    //- Target 'system' exists: detect the names of previously
    //  syncronized files that should need to be updated
    
    Info<< "--> Detect the names of previously syncronized files in 'system' folder <--" << endl;
    
    //---> a) Detect all files/folders names already syncronized
    
    //- Define dynamic list of detected file names
    word pathForFolderI = targetCaseSystemFolder+"/"; //It must end with "/"
    const char *pathForFolderIChar = (pathForFolderI).c_str();

    //- Define dynamic list of detected file names
    DynamicList<word> fileNamesInFolderI(0);
    
    #include "getFileNamesInFolder.H"
    
    //- Store file names list
    forAll(systemFoldFilesNames, fileI)
    {
        word fileNameToUpdate = systemFoldFilesNames[fileI];
        
        forAll(fileNamesInFolderI, foundFileI)
        {
            word fileNameAlreadyAvail = fileNamesInFolderI[foundFileI];
            
            if(fileNameAlreadyAvail == fileNameToUpdate)
            {
                alreadySyncrSystFiles[fileI] = true;
            }
        }
    }
}


Info<< "--> Syncronize 'system' folder inside '" << targetCaseName << "' directory! <--" << endl;

//- Syncronize all file names, removing the previously syncronized file names
forAll(alreadySyncrSystFiles, fileI)
{
    bool alreadySyncrFileI = alreadySyncrSystFiles[fileI];
    word fileIName = systemFoldFilesNames[fileI];
    
    //- Remove it, if previosuly syncr
    if(alreadySyncrFileI && force)
    {
        word fileToRemovePath = targetCaseSystemFolder+"/"+fileIName;
        
        #include "removeFile.H"
    }
    
    
    //- Copy new file
    if(!alreadySyncrFileI || force)
    {
        word sourceFilePath = systemFoldFilesSourcePaths[fileI]+"/"+fileIName;
        word toCopyPath = targetCaseSystemFolder;
        
        //- Handle "controlDict" case
        if(fileIName == "controlDict")
        {
            sourceFilePath += "Template";
            toCopyPath += "/"+fileIName;
        }
        
        //- Handle "functionObjects" for "closed manifolds" mesh types
        if
        (
            (fileIName == "functionObjects")
            &&
            (
                meshNamePrefix == "closedExhaust"
                ||
                meshNamePrefix == "closedIntake"
            )
        )
        {
            sourceFilePath += "ClosedManifolds";
            toCopyPath += "/"+fileIName;
        }
            
        #include "copyFile.H"
    }
}


Info<< tab << "Completed syncronization of files and dictionaries in 'constant' and 'system' folders of '" 
    << targetCaseName << "' target case." << nl << endl;
Info<< "--------------------------------" << endl;
    
