// **** Define target folder to allocate current mesh results

//* * * Define global folder for current cycle post-processing
word globalCasePrefix = globalMeshPrefix+"_postProc";



//* * * Variables for searching the available target cases for current mesh
label foundTargetCases = 0;
DynamicList<scalar> targetCaseStartTimes(0);
DynamicList<scalar> targetCaseEndTimes(0);

//- Store actual prefix of typeI mesh  
word actualMeshNamePrefix = meshNamePrefix;

if(meshNamePrefix == "case")
{
    switch(currDynamicMesh)
    {
        case FvMOTION:
            {
                //- Default case --> Do nothing!
                break;
            }
        case LAYERING:
            {
                actualMeshNamePrefix = actualMeshNamePrefix+"_"+word(dynamicMeshApproachName[currDynamicMesh]);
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
    
 
    
//* * * Check if global folder dir exist, otherwise create it!
bool globalCaseFolderExist = engineCycles.dirExist(globalCasePrefix);

if(!globalCaseFolderExist)
{
    //- Create "cycle_X_postProc" folder
    
    Info<< "Create '" << globalCasePrefix 
        << "' folder for '" << globalMeshPrefix << "' post-processing!" << endl;
        
    word postProcFolderPath = globalCasePrefix;
    
    #include "createPostProcFolder.H"
}
else
{
    //* * * Find available target cases for current mesh
    
    //- Define path for source mesh
    word pathForCase = globalCasePrefix+"/"; //It must end with "/"
    const char *pathForCaseChar = (pathForCase).c_str();
        
    //- Store prefix of typeI mesh  
    word meshNamePrefix = actualMeshNamePrefix;

    //- Search for target folders starting with prefix "meshNamePrefix".
    //  Here, the variables:
    //  -) foundTargetCases
    //  -) targetCaseStartTimes
    //  -) targetCaseEndTimes
    //  will be updated (ordered time lists), if found one or more target cases.  
    #include "findAvailableTargetCasesForMeshI.H"
    
    Info<< "For post-process the mesh called '" << meshName << "'";
        
    
    if(foundTargetCases > 0)
    {  
        Info<< ", detected n." << foundTargetCases << " target folders called:" << endl;
         
        forAll(targetCaseStartTimes, caseI)
        {
            //- Convert start-end times of target caseI folder as words.
            word targetCaseIStartTimeName = Foam::name(targetCaseStartTimes[caseI]);
            word targetCaseIEndTimeName = Foam::name(targetCaseEndTimes[caseI]);
            
            word targetFolderNameI = actualMeshNamePrefix+"_"+targetCaseIStartTimeName+"_"+targetCaseIEndTimeName;
            
            Info<< tab << "n." << caseI << ": '" << targetFolderNameI << "', covering the post-processing from " 
                << targetCaseStartTimes[caseI] << " [CAD] to "
                << targetCaseEndTimes[caseI] << " [CAD]" << endl;
        }
    }
    else
    {
        Info<< ", NO target folders are detected!" << endl;
    }
}


        

//* * * Check if compatible target cases are available for the current mesh times,
//      to identify if:
//      -) a target folder needs to be extended, or
//      -) the current mesh can simply included inside a target folder, or
//      -) a new target case folder needs to be created, because incompatible start/end times.

bool foundCompatibleTargetCase = false;

if(foundTargetCases > 0)
{
    //- Check which identified target cases are compatible with current mesh times
    //  and if their names need to be modified
    List<bool> compatibleTC(targetCaseStartTimes.size(), false);
    List<bool> modifyTCNames(targetCaseStartTimes.size(), false);
    List<scalar> newTCStartTimes(targetCaseStartTimes.size(), 0.0);
    List<scalar> newTCEndTimes(targetCaseStartTimes.size(), 0.0);
    
    forAll(targetCaseStartTimes, caseI)
    {
        //- Define target caseI start-end times
        scalar targetCaseIStartTime = targetCaseStartTimes[caseI];
        scalar targetCaseIEndTime = targetCaseEndTimes[caseI];

        //- Compare current mesh start-end times with target caseI ones
        //  and update target caseI times, accordingly.
        newTCStartTimes[caseI] = targetCaseIStartTime;
        newTCEndTimes[caseI] = targetCaseIEndTime;
        
        #include "compareMeshIAndTargetCaseTimes.H"
    }
    
    //-
    if(foundCompatibleTargetCase)
    {
        //- Detect if at least 1 target case name needs to 
        //  be modified. 
        //  If more than one target cases need to be modified,
        //  they will need to be merged: detected overall start/end times.
        bool modifyName = false;
        scalar minGlobalStartTime = GREAT;
        scalar maxGlobalEndTime = -GREAT;
        
        forAll(modifyTCNames, caseI)
        {
            if(modifyTCNames[caseI])
            {
                modifyName = true;
                
                //- Check if caseI start-time is earlier than previously stored value
                scalar startTimeCaseI = newTCStartTimes[caseI];                                
                if(startTimeCaseI < minGlobalStartTime)
                {
                    minGlobalStartTime = startTimeCaseI;
                }
                
                //- Check if caseI end-time is later than previously stored value
                scalar endTimeCaseI = newTCEndTimes[caseI];
                if(endTimeCaseI > maxGlobalEndTime)
                {
                    maxGlobalEndTime = endTimeCaseI;
                }
            }
        }
        
        //- Modify target case name
        if(modifyName)
        {
            bool foundFirstCase = false;
            
            //- Loop over all cases to modify
            forAll(modifyTCNames, caseI)
            {
                if(modifyTCNames[caseI])
                {
                    //- Old target case name, to modify
                    word oldCaseStartTimeName = Foam::name(targetCaseStartTimes[caseI]);
                    word oldCaseEndTimeName = Foam::name(targetCaseEndTimes[caseI]);
                    word oldTargetFolderName = globalCasePrefix+"/"+actualMeshNamePrefix+"_"+oldCaseStartTimeName+"_"+oldCaseEndTimeName;
                    
                    
                    //- Check if 1st target case to modify, among all compatibles target folders
                                                
                    if(!foundFirstCase)
                    {
                        //- First case to modify -> rename with start/end times
                        foundFirstCase = true;
                        
                        //- Update target case variables
                        targetCaseStartTimeName = Foam::name(minGlobalStartTime);
                        targetCaseEndTimeName = Foam::name(maxGlobalEndTime);
                        
                        targetCaseName = globalCasePrefix+"/"+actualMeshNamePrefix+"_"+targetCaseStartTimeName+"_"+targetCaseEndTimeName;
                        targetCaseConstantFolder = targetCaseName+"/constant";
                        targetCaseSystemFolder = targetCaseName+"/system";
                        
                        
                        //- Modify the target folder name
                        
                        Info<< tab << "--> Rename '" << oldTargetFolderName 
                            << "' folder as '" << targetCaseName 
                            << "' to include the post-processing of '" << meshName
                            << "' <--" << endl;
                        
                        string cmd;

                        cmd = "mv "+oldTargetFolderName+" "+targetCaseName;

                        label createPostProcFolder = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                        if(createPostProcFolder != 0)
                        {
                            Info<< "Error, utility aborted at "
                                << cmd << " aborted" << endl;
                            return 1;
                        }
                    }
                    else
                    {
                        //- Merge all next compatible cases to first one!
                        
                        Info<< tab << "--> Merge '" << oldTargetFolderName 
                            << "' folder inside '" << targetCaseName 
                            << "' as now they are connected! <--" << endl;
                        
                        
                        //- Merge 
                        //  (NOT raise error if some folders are not moved, because
                        //  if it is the case, it means that they already exists in the 
                        //  target case)
                        string cmd;

                        cmd = "mv "+oldTargetFolderName+"/* "+targetCaseName;

                        label mergePostProcFolder = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                        if(mergePostProcFolder != 0)
                        {
                            Info<< "-> WARNING: impossible to carry out the following operation: "
                                << cmd << endl;
                        }
                        
                        
                        //- Remove old empty folder
                        cmd = "rm -rf "+oldTargetFolderName;

                        label removeOldPostProcFolder = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                        if(removeOldPostProcFolder != 0)
                        {
                            Info<< "Error, utility aborted at "
                                << cmd << " aborted" << endl;
                            return 1;
                        }
                    }
                }
            }
        }
        else
        {
            label compatibleCaseCounter = 0;
            
            forAll(compatibleTC, caseI)
            {
                bool isCaseICompatible = compatibleTC[caseI];
                
                if(isCaseICompatible)
                {
                    compatibleCaseCounter++;
                    
                    if(compatibleCaseCounter > 1)
                    {
                        //- Found more than 1 compatible target case that does not need
                        //  a name modification --> ERROR!
                                    
                        FatalErrorIn("createPostProcFullCycleCase.C") 
                        << tab << "Detected n." << foundTargetCases
                        << " (more than 1) target folders BUT NO MODIFICATIONS" 
                        << " to their names has been detected!" << endl
                        << tab << "Check for inconsistencies!" << endl                
                        << exit(FatalError);
                    }
                    else
                    {
                        //- Found the first (and only) compatible target case that does not need
                        //  a name modification
                        
                        //- Update target case variables
                        targetCaseStartTimeName = Foam::name(targetCaseStartTimes[caseI]);
                        targetCaseEndTimeName = Foam::name(targetCaseEndTimes[caseI]);
                        
                        targetCaseName = globalCasePrefix+"/"+actualMeshNamePrefix+"_"+targetCaseStartTimeName+"_"+targetCaseEndTimeName;
                        targetCaseConstantFolder = targetCaseName+"/constant";
                        targetCaseSystemFolder = targetCaseName+"/system";
                        
                        Info<< tab << "--> Include the post-processing of '" << meshName 
                            << "' folder into the already available folder '" << targetCaseName << "' <--" << endl;
                    }
                }
            }
        }
    }
}



//* * * Check if a target case folder needs to be created or not on the basis of:
//      1) no target cases were found;
//      2) target cases were found but are not compatible with their start/end times.

if
(
    (foundTargetCases < 1)
    ||
    (!foundCompatibleTargetCase)
)
{
    //- No target cases are available/compatible --> create a new target case for the current mesh!
    
    //- Update target case variables
    targetCaseStartTimeName = meshStartTimeName;
    targetCaseEndTimeName = meshEndTimeName;
    
    targetCaseName = globalCasePrefix+"/"+actualMeshNamePrefix+"_"+targetCaseStartTimeName+"_"+targetCaseEndTimeName;
    targetCaseConstantFolder = targetCaseName+"/constant";
    targetCaseSystemFolder = targetCaseName+"/system";
            
            
    //- Create the folder
    word postProcFolderPath = targetCaseName;
    
    Info<< tab << "--> Create '" << postProcFolderPath 
        << "' folder for '" << meshName << "' post-processing! <--" << endl;
    
    #include "createPostProcFolder.H"
}

Info<< nl;


