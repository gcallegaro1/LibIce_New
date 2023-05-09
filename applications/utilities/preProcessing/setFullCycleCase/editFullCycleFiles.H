// * * * * EDIT all files inside the fullCycle case * * * * //
Info<< nl << "--------------------------------" << endl;
Info<< "    Edit the fullCycle files" << endl;

if(fullCycleSetupDict.found("filesToEdit"))
{
    forAll(filesToEdit, fileI)
    {
        //-- Read the file to be edited and the names of the user-defined dictionaries
        
        word fileIName = filesToEdit[fileI].first();
        List<word> fileIDictsName = filesToEdit[fileI].second();

        //-- Iterate over all specified file occurrencies 
        //   (different files with the same name can be edited at different positions)
        forAll(filesToEditDicts[fileI], dictI)
        {        
            fileName fileIToEdit = fileNamesToEdit[fileI][dictI];
            
            //- Check if file to edit exists
            bool fileToEditExists = isFile(fileIToEdit);

            if(fileToEditExists)
            {
                Info<< nl << "    ---> Editing file " << fileIToEdit << nl << endl;
                
                     
                //- Read file to edit
                IFstream    fileIStream(fileIToEdit);
                dictionary  fileToSet(fileIStream, false);
                
                
                
                //-- Read and write all user-defined entries
                
                //- Read user-defined dictionary, save its name and write on a plain file
                dictionary&  dictToRead(filesToEditDicts[fileI][dictI]); 
                word userDictName = fileIDictsName[dictI];
                fileName userDictInputFile = userDictName+"Input";
                
                writePlainDict
                (
                    userDictInputFile,
                    dictToRead,
                    debug
                );
                
                
                //- Read list of user entries            
                wordList dictToReadEntries(dictToRead.toc());
                
                //- Read user entries depending on the type and write to the file to be edited
                forAll(dictToReadEntries, entryI)
                {
                    //- Create dict entry name and its path dotted
                    word dictEntry = dictToReadEntries[entryI];
                    fileName dictEntryPathDotted = dictEntry;
                    
                    if
                    (
                        (dictEntry != "folderName")
                        &&
                        (dictEntry != "subFolderName")
                    )
                    {               
                        bool mainDictEntryToBeOverwritten = true;
                         
                        if(dictToRead.isDict(dictEntry))
                        {
                            dictionary firstLevelSubDict = dictToRead.subDict(dictEntry);
                            Switch firstLevelNewSubDict(firstLevelSubDict.lookupOrDefault("newSubDict",false)); 
                            
                            //- Check for sub-sub dictionaries only if the first level sub-dictionary
                            //  exists and has to be preserved/modified partially
                            if(!firstLevelNewSubDict)
                            {
                                //- Disable full overwriting of the whole dictionary
                                mainDictEntryToBeOverwritten = false;
                            
                           
//---->>                                 
                                //- Remove entry "newSubDict" before editing
                                if(firstLevelSubDict.found("newSubDict"))
                                {
                                    bool removedEntry = firstLevelSubDict.remove("newSubDict");
                                    
                                    //- Remove entry from user-defined dict file
                                    removeEntryFromDict
                                    (
                                        userDictInputFile,
                                        dictEntryPathDotted+"/newSubDict",
                                        test,
                                        debug
                                    );
                                    
                                    Info<< "         --> Removed disabled entry 'newSubDict' from dictionary " << firstLevelSubDict.name() << " before advancing!" << endl;
                                }
                                
                                
                                //- Check recursively if the sub-dictionary entry includes other sub-sub-dictionaries
                                bool foundSubSubDict = false;
                                
                                DynamicList<fileName> subDictEntryPathDotted(0);
                                DynamicList<fileName> subDictName(0);
                                DynamicList< DynamicList<fileName> > subDictEntryPathDottedDict(0);
                                DynamicList< DynamicList< List<word> > > subDictToReadEntries(0);
                                DynamicList< DynamicList< dictionary > > subDictToRead(0);
                                
                                //- 1st setp
                                DynamicList<fileName> firstSubDictEntryPathDottedDict(0);
                                DynamicList< List<word> > firstSubDictToReadEntries(0);
                                DynamicList<dictionary> firstSubDictToRead(0);
                                
                                //- Needed for 2nd step
                                DynamicList< List<word> > secondSubDictToReadEntries(0);
                                DynamicList<dictionary> secondSubDictToRead(0);
                                
                                    
                                //- Read user-defined sub-dictionary 
                                firstSubDictToRead.append(firstLevelSubDict);
                                subDictToRead.append(firstSubDictToRead);
                                
                                //- Read list of user-defined entries inside the sub-dictionary           
                                List<word> firstSubDictToReadEntriesI(firstLevelSubDict.toc());
                                firstSubDictToReadEntries.append(firstSubDictToReadEntriesI);
                                subDictToReadEntries.append(firstSubDictToReadEntries);
                                
                                forAll(firstSubDictToReadEntriesI, firstEntryI)
                                {
                                    //- Create dict entry name and its path dotted
                                    word dictEntryI = firstSubDictToReadEntriesI[firstEntryI];
                                    fileName dictEntryPathDottedI = dictEntry+"/"+dictEntryI; 
                                    
                                    //- Check if dictEntryI is a sub-sub dictionary
                                    if(firstLevelSubDict.isDict(dictEntryI))
                                    {
                                        //- Read entry "newSubDict" if present
                                        dictionary downLevelSubDict = firstLevelSubDict.subDict(dictEntryI);
                                        Switch downLevelNewSubDict(downLevelSubDict.lookupOrDefault("newSubDict",false));
                                        
                                        //- Remove entry "newSubDict" before editing, if present
                                        if(downLevelSubDict.found("newSubDict"))
                                        {
                                            bool removedEntry = downLevelSubDict.remove("newSubDict");
                                            
                                            //- Remove entry from user-defined dict file
                                            removeEntryFromDict
                                            (
                                                userDictInputFile,
                                                dictEntryPathDottedI+"/newSubDict",
                                                test,
                                                debug
                                            );
                                            
                                            Info<< "         --> Removed entry 'newSubDict' from dictionary " 
                                            << downLevelSubDict.name()
                                            << " before advancing!" 
                                            << endl;
                                        }
                    
                                        if(downLevelNewSubDict)
                                        {
                                                Info<< "         --> Dictionary " 
                                                << downLevelSubDict.name() 
                                                << " will be overwritten!"
                                                << endl;
                                                
                                            //- Save its path dotted to overwrite
                                            subDictEntryPathDotted.append(dictEntryPathDottedI);
                                            subDictName.append(downLevelSubDict.name());
                                        }
                                        else
                                        {
                                            //- Read user-defined sub-sub-dictionary
                                            secondSubDictToRead.append(downLevelSubDict);
                                            
                                            
                                            //- Read list of user-defined entries inside the sub-sub-dictionary           
                                            List<word> newSubDictToReadEntriesI(downLevelSubDict.toc());
                                            secondSubDictToReadEntries.append(newSubDictToReadEntriesI);
                                            
                                            //- Save its path dotted for next sub-dicts
                                            firstSubDictEntryPathDottedDict.append(dictEntryPathDottedI);
                                        }
                                    }
                                    else
                                    {
                                        //- Save its path dotted to overwrite
                                        subDictEntryPathDotted.append(dictEntryPathDottedI);
                                        subDictName.append(firstLevelSubDict.name());
                                    }    
                                }
                                
                                
                                if(debug)
                                {
                                        Info<< "         --> subDictEntryPathDotted =  " 
                                                    << subDictEntryPathDotted
                                                    << endl;
                                        Info<< "         --> firstSubDictEntryPathDottedDict =  " 
                                                    << firstSubDictEntryPathDottedDict
                                                    << endl;
                                        Info<< "         --> secondSubDictToReadEntries =  " 
                                                    << secondSubDictToReadEntries
                                                    << endl;
                                }
                                    
                                            
                                //- Save lists of path dotted for next sub-dicts
                                subDictEntryPathDottedDict.append(firstSubDictEntryPathDottedDict);
                                
                                //- Save dict and toc of sub-sub dict to read
                                subDictToRead.append(secondSubDictToRead);
                                subDictToReadEntries.append(secondSubDictToReadEntries);
                                
                                
                                if(debug)
                                {
                                        Info<< "         --> subDictEntryPathDotted =  " 
                                                    << subDictEntryPathDotted
                                                    << endl;
                                        Info<< "         --> subDictName =  " 
                                                    << subDictName
                                                    << endl;
                                                    
                                        Info<< "         --> subDictEntryPathDottedDict =  " 
                                                    << subDictEntryPathDottedDict
                                                    << endl;
                                        Info<< "         --> subDictToReadEntries =  " 
                                                    << subDictToReadEntries
                                                    << endl;
                                        Info<< "         --> subDictToRead =  " 
                                                    << subDictToRead
                                                    << endl;
                                }
                                            
                                            
                                
                                label subSubDict = 1;
                                
                                do 
                                {
                                    foundSubSubDict = false;
                                    
                                    //- Needed for step n
                                    DynamicList<fileName> newSubDictEntryPathDottedDict(0);
                                    DynamicList< List<word> > newSubDictToReadEntries(0);
                                    DynamicList<dictionary> newSubDictToRead(0);
                                    
                                    
                                    forAll(subDictToReadEntries[subSubDict], subEntryI)
                                    {
                                        forAll(subDictToReadEntries[subSubDict][subEntryI], subSubEntryI)
                                        {
                                            //- Create entry name
                                            word dictEntryI = subDictToReadEntries[subSubDict][subEntryI][subSubEntryI];
                                            fileName dictEntryPathDottedDictI = subDictEntryPathDottedDict[subSubDict-1][subEntryI]+"/"+dictEntryI; 
                                            
                                            //- Check if dictEntryI is a sub-sub dictionary
                                            if(subDictToRead[subSubDict][subEntryI].isDict(dictEntryI))
                                            {
                                                //- Read entry "newSubDict" if present
                                                dictionary downLevelSubDict = subDictToRead[subSubDict][subEntryI].subDict(dictEntryI);
                                                Switch downLevelNewSubDict(downLevelSubDict.lookupOrDefault("newSubDict",false));
                                                
                                                //- Remove entry "newSubDict" before editing, if present
                                                if(downLevelSubDict.found("newSubDict"))
                                                {
                                                    bool removedEntry = downLevelSubDict.remove("newSubDict");
                                                    
                                                    //- Remove entry from user-defined dict file
                                                    removeEntryFromDict
                                                    (
                                                        userDictInputFile,
                                                        dictEntryPathDottedDictI+"/newSubDict",
                                                        test,
                                                        debug
                                                    );
                                                    
                                                    Info<< "         --> Removed entry 'newSubDict' from dictionary " 
                                                    << downLevelSubDict.name()
                                                    << " before advancing!" 
                                                    << endl;
                                                }
                            
                                                if(downLevelNewSubDict)
                                                {
                                                    
                                    
                                                    Info<< "         --> Dictionary " 
                                                        << downLevelSubDict.name() 
                                                        << " will be overwritten!"
                                                        << endl;
                                                        
                                                    //- Save its path dotted to overwrite
                                                    subDictEntryPathDotted.append(dictEntryPathDottedDictI);
                                                    subDictName.append(downLevelSubDict.name());
                                                }
                                                else
                                                {
                                                    foundSubSubDict = true;
                                                    
                                                    //- Read user-defined sub-sub-dictionary
                                                    newSubDictToRead.append(downLevelSubDict);  
                                                    
                                                    //- Read list of user-defined entries inside the sub-sub-dictionary           
                                                    List<word> newSubDictToReadEntriesI(downLevelSubDict.toc());
                                                    newSubDictToReadEntries.append(newSubDictToReadEntriesI); 
                                                    
                                                    //- Save its path dotted for next sub-dicts
                                                    newSubDictEntryPathDottedDict.append(dictEntryPathDottedDictI);
                                                }                                                                               
                                            }
                                            else
                                            {
                                                //- Save its path dotted to overwrite
                                                subDictEntryPathDotted.append(dictEntryPathDottedDictI);
                                                subDictName.append(subDictToRead[subSubDict][subEntryI].name());
                                                
                                                
                                                if(debug)
                                                {
                                                        Info<< "         --> in 'while-loop', not sub-dict: subDictEntryPathDotted =  " 
                                                        << subDictEntryPathDotted
                                                        << endl;
                                                        
                                                        Info<< "         --> in 'while-loop', not sub-dict: subDictName =  " 
                                                        << subDictName
                                                        << endl;
                                                }
                                            }
                                        }
                                    }
                                    
                                    
                                    //- Save dict and toc of sub-sub dict to read
                                    if(foundSubSubDict)
                                    {
                                        subDictToRead.append(newSubDictToRead);
                                        subDictToReadEntries.append(newSubDictToReadEntries); 
                                        subDictEntryPathDottedDict.append(newSubDictEntryPathDottedDict);                                       
                                    }
                                    
                                    
                                    if(debug)
                                    {
                                            Info<< "         --> in while subDictEntryPathDotted =  " 
                                                << subDictEntryPathDotted
                                                << endl;
                                            Info<< "         --> in while newSubDictEntryPathDottedDict =  " 
                                                << newSubDictEntryPathDottedDict
                                                << endl;
                                    }
                                    
                                    
                                    subSubDict++;
                                          
                                }
                                while (foundSubSubDict);
                                

                                
                                //- Set entries of all user-defined sub-sub-dictionaries
                                forAll(subDictEntryPathDotted, entrI)
                                {
                                    //- Set all user-defined sub-sub dictionaries entries
                                    setEntryFromDict
                                    (
                                        fileIToEdit,
                                        subDictEntryPathDotted[entrI],
                                        userDictInputFile,
                                        test,
                                        debug
                                    );
                                    
                                    Info<< "         --> Added or modified entry " << subDictEntryPathDotted[entrI] 
                                        << " from sub-dictionary " << subDictName[entrI]
                                        << endl;
                                }   
                            }
                        }
                        
                        //- Overwrite the main dict entry form user-defined dict to the file to edit
                        //  (done in case of non-dict entry or for sub-dictionary that are
                        //  added or re-defined.
                        if(mainDictEntryToBeOverwritten)
                        {
                            //- If entry is sub-dict, remove the "newSubDict" flag from the input dictionary
                            if(dictToRead.isDict(dictEntry))
                            {
                                bool removedEntry = dictToRead.subDict(dictEntry).remove("newSubDict");
                                    
                                //- Remove entry from user-defined dict file
                                removeEntryFromDict
                                (
                                    userDictInputFile,
                                    dictEntryPathDotted+"/newSubDict",
                                    test,
                                    debug
                                );
                                
                                Info<< "         Removed entry 'newSubDict' from dictionary " << dictToRead.subDict(dictEntry).name() << " before overwriting!" << endl;
                            }
                            
                            //- Set the target entry according to user definition
                            setEntryFromDict
                            (
                                fileIToEdit,
                                dictEntryPathDotted,
                                userDictInputFile,
                                test,
                                debug
                            );
                            
                            Info<< "         Added or modified entry " << dictEntryPathDotted 
                                << " from dictionary " << dictToRead.name() << endl;
                        }
                    }
                }
                
                deleteFile
                (
                    userDictInputFile,
                    test,
                    debug
                );
            
            }
            else
            {
                Info<< nl << "    ---> File '" << fileIToEdit << "' does not exist! -> DO NOT EDIT"<< nl << endl;
            }
        }
    }
}
