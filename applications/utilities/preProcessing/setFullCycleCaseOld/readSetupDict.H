// * * * * READ the input fullCycleSetupDict * * * * //

const fileName controlFileName = args[1];

IFstream controlFile(controlFileName);

if (!controlFile.good())
{
    FatalErrorIn(args.executable())
        << "Cannot read file " << controlFileName
        << exit(FatalError);
}

dictionary fullCycleSetupDict(controlFile);    //<------Previously "engineSetup"




// * * * * Read the basic information for the fullCycleCase setup * * * * //

//- Name of the existing (or new) fullCycleCase to set
word caseName(fullCycleSetupDict.lookup("caseName"));

//- Name of the template folder for the fullCycleCase to set
word caseSetupName(fullCycleSetupDict.lookup("caseSetupName"));

//- Name of the basic setup folder for all fullCycle meshes (positioned inside "caseSetupName" folder)
word basicCaseSetupName(fullCycleSetupDict.lookup("basicCaseSetupName"));

//- Time from which the fullCycle case is set
scalar startTime = readScalar(fullCycleSetupDict.lookup("startTime"));
startTime = roundScalar(startTime,1,debug);

//- Time to which the fullCycle case is set
scalar endTime = readScalar(fullCycleSetupDict.lookup("endTime"));
endTime = roundScalar(endTime,1,debug);

if(!(startTime < (endTime+0.001)))
{
    FatalError  << "    For '" << basicCaseSetupName << "' folder:" << nl
                << "    --> The selected endTime = " << endTime << " is NOT GREATER or EQUAL than the selected startTime = " << startTime
                << abort(FatalError) << endl;
}
else
{
    Info << nl << "    For '" << basicCaseSetupName << "' folder, read:" << nl
                << "    --> startTime = " << startTime << nl
                << "    --> endTime = " << endTime << nl << endl;
}




// * * * * Read all bool options * * * * //

//- Do you want to remove all log files written frome the utility?
Switch purgeLogFiles(fullCycleSetupDict.lookupOrDefault("purgeLogFiles",false));

//- Do you want to create a new fullCycleCase from an existing mesh?
Switch createNewCase(fullCycleSetupDict.lookup("createNewCase"));




// * * * * Read additional folders for the fullCycleCase setup and create folders and times lists * * * * //

//- Create lists of setup folders
DynamicList<word> setupFolders(0);
DynamicList<scalar> setupStartTimes(0);
DynamicList<scalar> setupEndTimes(0);

//- Append as 1st element the "basicCaseSetupName"
setupFolders.append(basicCaseSetupName);
setupStartTimes.append(startTime);
setupEndTimes.append(endTime);

//- Append, if present, ordered list of "additionalCaseSetupNames"
if (fullCycleSetupDict.found("additionalCaseSetupNames"))
{
    //- Ordered list of additional folders to achieve an advanced fullCycleCase setup
    List< Tuple2< word, Tuple2<scalar,scalar> > > addCaseSetupNames(fullCycleSetupDict.lookup< List< Tuple2< word, Tuple2<scalar,scalar> > > >("additionalCaseSetupNames"));

    forAll(addCaseSetupNames, caseI)
    {
        word caseSetupName = addCaseSetupNames[caseI].first();        
        scalar caseSetupStartTime = addCaseSetupNames[caseI].second().first();       
        scalar caseSetupEndTime = addCaseSetupNames[caseI].second().second();
        
        caseSetupStartTime = roundScalar(caseSetupStartTime,1,debug);
        caseSetupEndTime = roundScalar(caseSetupEndTime,1,debug);
        
        if(!(caseSetupStartTime < (caseSetupEndTime+0.001)))
        {
            FatalError  << "    For '" << caseSetupName << "' folder:" << nl
                        << "    --> The selected endTime = " << caseSetupEndTime << " is NOT GREATER or EQUAL than the selected startTime = " << caseSetupStartTime 
                        << abort(FatalError) << endl;
        }
        else
        {
            Info << nl << "    For '" << caseSetupName << "' folder, read:" << nl
                        << "    --> startTime = " << caseSetupStartTime << nl
                        << "    --> endTime = " << caseSetupEndTime << nl << endl;
        }
        
        setupFolders.append(caseSetupName);
        setupStartTimes.append(caseSetupStartTime);
        setupEndTimes.append(caseSetupEndTime);
    }   
}





// * * * * Read all sub-dictionaries * * * * //

dictionary createNewCaseDict(fullCycleSetupDict.subDict("createNewCaseDict"));

fileName meshPath("./none");
    
if(createNewCase)
{
    fileName meshPathFromDict(createNewCaseDict.lookup("meshPath"));
    meshPath = meshPathFromDict;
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
                word folderName(dictIDict.lookup("folderName"));
                word subFolderPath("");
                
                if(dictIDict.found("subFolderName"))
                {
                    fileName subFolderName(dictIDict.lookup("subFolderName"));
                    subFolderPath = folderName+"/"+subFolderName;
                }
                else
                {
                    subFolderPath = folderName;
                }
                
                fileIPath[dictI] = caseName+"/"+subFolderPath+"/"+fileIName;
                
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



