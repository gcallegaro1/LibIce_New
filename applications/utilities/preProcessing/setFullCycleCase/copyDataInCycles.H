// **** Set the each cycle case with the edited files and dictionaries

forAll(cyclesNames, cycleI)
{
    word currCycleCaseName = cyclesNames[cycleI];
     
    Info<< "--------------------------------" << endl;
    Info<< tab << "Set the '" << currCycleCaseName << "' case" << endl;


    //- Copy user-specified folders and files
    List<word> itemsToCopy = cyclesFoldersAndFilesToCopy[cycleI];
    
    if(itemsToCopy.size() > 0)
    {
        Info<< nl << tab << "---> Copying from folder '" << globalCaseSetupName 
                         << "' the following user-specified folders and files:" << nl << endl;
        
        forAll(itemsToCopy, itemI)
        {
            Info<< tab << tab << " " << itemsToCopy[itemI] << endl;      
              
            string copyItem = "cp -r "+globalCaseSetupName+"/"+itemsToCopy[itemI];
            copyItem += " "+currCycleCaseName;
            label iRun0 = runCommand(copyItem, test);
        }
    }
    
    
    //- Loop over all available mesh types
    forAll(meshTypesPrefix, meshTypeI)
    {
        //- Store prefix of typeI mesh  
        word meshIPrefix = meshTypesPrefix[meshTypeI];
        
        Info<< nl << tab << "Initialize meshes of type '" << meshIPrefix << "'" << endl;
        
        forAll(setupFolders[cycleI][meshTypeI], caseI)
        {
            word    folderI = setupFolders[cycleI][meshTypeI][caseI];
            scalar  startTimeI = setupStartTimes[cycleI][meshTypeI][caseI];
            scalar  endTimeI = setupEndTimes[cycleI][meshTypeI][caseI];
            
            Info<< nl << tab << "---> Copying data from folder '" << folderI << "' to:" << nl << endl;

            
            //- Copy inside selected time-interval
            
            label initMeshes = 0;
            scalar deltaT = 0.1;
            scalar smallDeltaT = 0.001;
            
            for
            (
                label deltaTimeI = 0; 
                (startTimeI + (deltaT*deltaTimeI)) < (endTimeI+smallDeltaT); 
                deltaTimeI++
            )
            {
                scalar curAngle = startTimeI + (deltaT*deltaTimeI);
                curAngle = roundScalar(curAngle,1,debug);
                
                
                //- Define meshI name
                word meshI = currCycleCaseName+"/";
                
                word angle = Foam::name(curAngle);
                
                if(meshIPrefix == meshTypesPrefix[0])
                {
                    //- Type "case"
                    scalar iTime = curAngle;
                    #include "getCaseName.H"
                          
                    meshI += "case"+angle;
                }
                else if(meshIPrefix == meshTypesPrefix[1])
                {
                    //- Type "closedExhaust"
                    meshI += "closedExhaust_"+angle;
                }
                else if(meshIPrefix == meshTypesPrefix[2])
                {
                    //- Type "closedIntake"
                    meshI += "closedIntake_"+angle;
                }
                else
                {
                    FatalError  << tab << "--> Not defined mesh of type '" << meshIPrefix << "'!"
                                << abort(FatalError) << endl;
                } 
                
                bool meshIExists = dirExist(meshI);
                
                if(meshIExists)
                {
                    bool timeFolderExists = dirExist(folderI+"/0");
                    bool constFolderExists = dirExist(folderI+"/constant");
                    bool systemFolderExists = dirExist(folderI+"/system");
                    
                    word cleanedTimeFold = "no";
                    word copiedTimeFold = "no";
                    word copiedConstFold = "no";
                    word copiedSystFold = "no";
                    
                    if(timeFolderExists)
                    {
                        //- Check if start time folder needs to be cleaned
                        //  before copying new files
                        if(cleanCyclesStartTimeFolders[cycleI])
                        {
                            string cleanTimeI = "rm -rf "+meshI+"/"+Foam::name(curAngle)+"/*";           
                            label iRunTime = runCommand(cleanTimeI, test, debug);
                            
                            cleanedTimeFold = "YES";
                        }
                        
                        //- Copy time folder
                        string copyTimeI = "cp -r "+folderI+"/0/* "+meshI+"/"+Foam::name(curAngle);
                        label iRunTime = runCommand(copyTimeI, test, debug);
                        
                        copiedTimeFold = "YES";
                    }
                    
                    if(constFolderExists)
                    {
                        //- Copy constant folder
                        string copyConstantI = "cp -r "+folderI+"/constant/* "+meshI+"/constant";           
                        label iRunConst = runCommand(copyConstantI, test, debug);  
                        
                        copiedConstFold = "YES"; 
                    }
                    
                    if(systemFolderExists)
                    {
                        //- Copy system folder
                        string copySystemI = "cp -r "+folderI+"/system/* "+meshI+"/system";           
                        label iRunSyst = runCommand(copySystemI, test, debug);  
                        
                        copiedSystFold = "YES"; 
                    }
                    
                    if(timeFolderExists || constFolderExists || systemFolderExists)
                    {
                        initMeshes++;
                    }
                               
                    Info<< tab << tab << " " << meshI << ", cleaned: " << Foam::name(curAngle) << " = " << cleanedTimeFold 
                                                            << ", copied: 0 = " << copiedTimeFold
                                                            << ", constant = " << copiedConstFold
                                                            << ", system = " << copiedSystFold 
                                                            << endl;            
                }
            }
            
            Info<< nl << tab << "---> Set n." 
                            << initMeshes << " mesh cases of type '" 
                            << meshIPrefix << "' from folder '" 
                            << folderI << "'"<< nl << nl << endl;
        }
    }
}
