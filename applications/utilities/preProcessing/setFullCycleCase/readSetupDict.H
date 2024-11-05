// * * * * READ the input fullCycleSetupDict * * * * //

const fileName controlFileName = args[1];

IFstream controlFile(controlFileName);

if (!controlFile.good())
{
    FatalErrorIn(args.executable())
        << "Cannot read file " << controlFileName
        << exit(FatalError);
}

dictionary fullCycleSetupDict(controlFile);




// * * * * Read the basic information for the fullCycleCase setup * * * * //

//- Total number of consecutive cycles to initialize.
label nTotCycles(fullCycleSetupDict.lookup<label>("nTotCycles"));

//- Name of the folder including all conditions to set
word globalCaseSetupName(fullCycleSetupDict.lookup("caseSetupName"));




// * * * * Read all bool options * * * * //

//- Do you want to remove all log files written frome the utility?
Switch purgeLogFiles(fullCycleSetupDict.lookupOrDefault<Switch>("purgeLogFiles",false));




// * * * * Read all sub-dictionaries of each cycle to initialize * * * * //

//- Create the lists for all cycles to initialize
List<dictionary> cyclesDicts(nTotCycles);
List<word> cyclesNames(nTotCycles);
List<Switch> updateMeshes(nTotCycles);
List<word> cyclesMeshFolders(nTotCycles);
List<Switch> cleanCyclesStartTimeFolders(nTotCycles);
List< List<word> > cyclesFoldersAndFilesToCopy(nTotCycles);

//- Create list of prefix of allowed mesh types
wordList meshTypesPrefix(3);
meshTypesPrefix[0] = "case";
meshTypesPrefix[1] = "closedExhaust";
meshTypesPrefix[2] = "closedIntake";
            
//- Create lists of setup folders for each mesh type inside each cycle to initialize
List< DynamicList<word> > setupFoldersMeshTypeI(meshTypesPrefix.size());
List< DynamicList<scalar> > setupStartTimesMeshTypeI(meshTypesPrefix.size());
List< DynamicList<scalar> > setupEndTimesMeshTypeI(meshTypesPrefix.size());

List< List< DynamicList<word> > > setupFolders(nTotCycles, setupFoldersMeshTypeI);
List< List< DynamicList<scalar> > > setupStartTimes(nTotCycles, setupStartTimesMeshTypeI);
List< List< DynamicList<scalar> > > setupEndTimes(nTotCycles, setupEndTimesMeshTypeI);


forAll(cyclesDicts, cycleI)
{
    cyclesNames[cycleI] = "cycle_"+Foam::name(cycleI);
    cyclesDicts[cycleI] = fullCycleSetupDict.subDict(cyclesNames[cycleI]);
    
    Info<< "--------------------------------" << endl;
    Info << tab << "Reading '" << cyclesNames[cycleI] << "' sub-dictionary" << nl << endl;
    
    
    //- Read if cycle has to be initialized as a previous cycle
    bool initAsPrevCycle = false;
    
    if
    (
        cyclesDicts[cycleI].found("initAsCycle")
        &&
        (cycleI > 0)
    )
    {
        label initAsCycle(cyclesDicts[cycleI].lookup<label>("initAsCycle"));
        
        if(initAsCycle > cycleI)
        {
            FatalError  << tab << "--> Current cycle can be initialized according to its own dictionary or previous cycle dictionaries." << nl
                        << tab << tab << "Please specify 'initAsCycle' entry < or = to '" << cycleI << "' value"
                        << tab << tab << "OR"
                        << tab << tab << "remove it!"
                        << abort(FatalError) << endl;
        }
        else
        {
            word cycleDictNameToUse = "cycle_"+Foam::name(initAsCycle);
            cyclesDicts[cycleI] = fullCycleSetupDict.subDict(cycleDictNameToUse);
            
            Info << tab << "--> Current cycle will be initialized according to '" << cycleDictNameToUse 
                    << "' sub-dictionary!" << nl << endl;
        }
    }    
    
    
    //- Read if mesh needs to be syncronized
    updateMeshes[cycleI] = cyclesDicts[cycleI].lookupOrDefault<Switch>("updateMesh",false);
    
    //- Read if user-defined path for mesh syncr has been specified
    cyclesMeshFolders[cycleI] = cyclesDicts[cycleI].lookupOrDefault<word>("userDefMeshPath","meshEngineCycle");
    
    //- If cycleI folder does not exists, force update mesh!
    bool cycleIDirExists = dirExist(cyclesNames[cycleI]);
    
    if(!cycleIDirExists)
    {
        Info << tab << "--> Directory '" << cyclesNames[cycleI] 
                    << "' does not exist: it will be created and mesh syncronized with '" 
                    << cyclesMeshFolders[cycleI] << "' folder" << nl << endl;

        updateMeshes[cycleI] = true;
    }
    
    //- Start time folder of each mesh inside the current cycles needed to be cleaned before setup?
    cleanCyclesStartTimeFolders[cycleI] = cyclesDicts[cycleI].lookupOrDefault<Switch>("cleanStartTimeFolders",false);
    
    //- Read list of foldes and files that need to be copied inside current cycle folder.
    if(cyclesDicts[cycleI].found("foldersAndFilesToCopy"))
    {
        cyclesFoldersAndFilesToCopy[cycleI] = cyclesDicts[cycleI].lookup< List<word> >("foldersAndFilesToCopy");
    }
    
    
    // * * * * Read ordered list of setup folders to set the current cycle conditions for meshes of type "case" * * * * //

    forAll(meshTypesPrefix, meshI)
    {
        word meshIPrefName = meshTypesPrefix[meshI];
        
        //- Append, if present, ordered list of "meshIPrefName"
        if (cyclesDicts[cycleI].found(meshIPrefName))
        {
            Info << tab << "--> Reading folders setup for '" << meshIPrefName << "' mesh type:" << endl;
            
            //- Ordered list of folders to fulfill the current cycle setup
            List< Tuple2< word, Tuple2<scalar,scalar> > > folderSetupNames(cyclesDicts[cycleI].lookup< List< Tuple2< word, Tuple2<scalar,scalar> > > >(meshIPrefName));

            forAll(folderSetupNames, caseI)
            {
                word caseSetupName = globalCaseSetupName+"/"+folderSetupNames[caseI].first();        
                scalar caseSetupStartTime = folderSetupNames[caseI].second().first();       
                scalar caseSetupEndTime = folderSetupNames[caseI].second().second();
                
                caseSetupStartTime = roundScalar(caseSetupStartTime,1,debug);
                caseSetupEndTime = roundScalar(caseSetupEndTime,1,debug);
                
                if(!(caseSetupStartTime < (caseSetupEndTime+0.001)))
                {
                    FatalError  << tab << "For '" << caseSetupName << "' folder:" << nl
                                << tab << "--> The selected endTime = " << caseSetupEndTime << " is NOT GREATER or EQUAL than the selected startTime = " << caseSetupStartTime 
                                << abort(FatalError) << endl;
                }
                else
                {
                    Info << tab << tab << "For '" << caseSetupName << "' folder, read:" << nl
                         << tab << tab << "--> startTime = " << caseSetupStartTime << nl
                         << tab << tab << "--> endTime = " << caseSetupEndTime << nl << endl;
                }
                
                //- Update lists of setup folders for current mesh type inside current cycle
                //  (if "meshIPrefName" not found, empty lists will be added).
                setupFolders[cycleI][meshI].append(caseSetupName);
                setupStartTimes[cycleI][meshI].append(caseSetupStartTime);
                setupEndTimes[cycleI][meshI].append(caseSetupEndTime);
            }   
        }
    }
}







// * * * * Read any dictionary that the user would like to edit * * * * //

DynamicList<word> dictsToEdit(0);
DynamicList<dictionary> dictsToEditDicts(0);


//- Read from dictionary
if (fullCycleSetupDict.found("dictsToEdit"))
{
    List<word> readListOfDicts(fullCycleSetupDict.lookup< List<word> >("dictsToEdit"));
    dictsToEdit.append(readListOfDicts);
    
    forAll(dictsToEdit, dictI)
    {
        word dictIDictName = dictsToEdit[dictI]+"SubDict";
        
        if (fullCycleSetupDict.found(dictIDictName))
        {
            const dictionary& dictIDict = fullCycleSetupDict.subDict(dictIDictName);
            dictsToEditDicts.append(dictIDict);
            
        }
        else
        {            
            FatalErrorIn
            (
                "setFullCycleCase.C"
            )   << "    --> '" << dictIDictName << "' not found in " << fullCycleSetupDict.name() << " dictionary. " << nl
                << "        Please add the '" << dictIDictName << "' in " << fullCycleSetupDict.name() << " dictionary" << nl
                << "            or " << nl 
                << "        remove the field " <<  dictsToEdit[dictI] << " from 'dictsToEdit' list in " << fullCycleSetupDict.name() << " dictionary."
                << abort(FatalError);
        }
    }
}






// * * * * Read any file that the user would like to edit * * * * //

DynamicList< Tuple2<word, List<word> > > filesToEdit(0);
DynamicList< List<dictionary> > filesToEditDicts(0);
DynamicList< List<fileName> > fileNamesToEdit(0);


//- Read from dictionary
if (fullCycleSetupDict.found("filesToEdit"))
{
    List< Tuple2<word, List<word> > > readListOfFilesAndDicts(fullCycleSetupDict.lookup< List< Tuple2<word, List<word> > > >("filesToEdit"));
    filesToEdit.append(readListOfFilesAndDicts);
    
    forAll(filesToEdit, fileI)
    {
        word fileIName = filesToEdit[fileI].first();
        List<word> fileIDictsName = filesToEdit[fileI].second();        
        List<dictionary> fileIDicts(fileIDictsName.size());
        List<fileName> fileIPath(fileIDictsName.size());
        
        //- Store the names of user-defined dictionaries to read and all file names to edit
        forAll(fileIDictsName, dictI)
        {
            word fileIDictName = fileIDictsName[dictI];
            
            if (fullCycleSetupDict.found(fileIDictName))
            {
                //- Store the user-defined dictionary to read
                const dictionary& dictIDict = fullCycleSetupDict.subDict(fileIDictName);
                fileIDicts[dictI] = dictIDict;
                
                //- Store the file name to edit
                fileName folderName(dictIDict.lookup("folderName"));
                fileIPath[dictI] = folderName+"/"+fileIName;
                
            }
            else
            {            
                FatalErrorIn
                (
                    "setFullCycleCase.C"
                )   << "    --> '" << fileIDictName << "' not found in " << fullCycleSetupDict.name() << " dictionary. " << nl
                    << "        Please add the '" << fileIDictName << "' in " << fullCycleSetupDict.name() << " dictionary" << nl
                    << "            or " << nl 
                    << "        remove its specification next to file '" <<  fileIName << "' from 'filesToEdit' list in " << fullCycleSetupDict.name() << " dictionary."
                    << abort(FatalError);
            }
        }
        
        
        //- Check if multiple dictionaries are defined for the same file
        forAll(fileIPath, dictI)
        {
            for
            (
                label k = dictI+1; 
                k < fileIPath.size(); 
                k++
            )
            {
                if(fileIPath[dictI] == fileIPath[k])
                {
                    FatalErrorIn
                    (
                        "setFullCycleCase.C"
                    )   << "    --> File " << fileIPath[dictI] << " will be modified by more than one dictionary inside " << fullCycleSetupDict.name() << " dictionary. " << nl
                        << "        For example by " << fileIDicts[dictI].name() << " and " << fileIDicts[k].name() << " sub-dictionaries." << nl
                        << "        Please keep ONLY ONE of them."
                        << abort(FatalError);
                }
            
            }  
        }
        
        
        //- Update dynamic lists
        filesToEditDicts.append(fileIDicts);
        fileNamesToEdit.append(fileIPath);
    }
}



