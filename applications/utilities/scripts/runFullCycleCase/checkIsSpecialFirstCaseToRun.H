// ****** CHECK if this is a "special" first case to run, namely: "isFirstCaseWithTimeInsideMesh" or "isFirstCaseMapOnly"

if(iCycle == engineCycles.nCycleStartTime())
{   
    scalar tol = 0.001;
    
    //- Mesh case features
    word globalMeshPrefix = engineCycles.curCyclePrefixPath(); 
    word caseName = engineCycles.meshNames()[iMesh]; 
    word caseNamePrefix = engineCycles.meshNamesPrefix()[iMesh];
    scalar caseStartTime = engineCycles.startTimes()[iMesh];
    word caseEndTimeName = Foam::name(engineCycles.endTimes()[iMesh]);
    
    word caseEndTimeFolderPath = globalMeshPrefix+"/"+caseName+"/"+caseEndTimeName;
    
    //- Check if endTime dir exist or if "processor" folder exist    
    bool caseEndTimeFolderExist = engineCycles.dirExist(caseEndTimeFolderPath);
    
    
    
    //- Start-time features
    word userStartTimeName = Foam::name(engineCycles.startTime());
    word userStartTimeFolderPath = globalMeshPrefix+"/"+caseName+"/"+userStartTimeName;
    word userStartTimeFolderPathInProc0 = globalMeshPrefix+"/"+caseName+"/processor0/"+userStartTimeName;
    
    //- Check if startTime dir exist or if "processor" folder exist    
    bool userStartTimeFolderExist = engineCycles.dirExist(userStartTimeFolderPath);
    bool userStartTimeFolderInProc0Exist = engineCycles.dirExist(userStartTimeFolderPathInProc0);
    
    
    
    if
    (
        engineCycles.startTime() > (engineCycles.startTimes()[iMesh]-tol)
        &&
        engineCycles.startTime() < engineCycles.endTimes()[iMesh]
    )
    {
        //- Start-time belongs to iMesh and it is >= of the iMesh start-time
        
        //- 1) Check for "isFirstCaseMapOnly"
        if(onlyMapFieldsAtStartCase)
        {
            if(caseEndTimeFolderExist)
            {
                isFirstCaseMapOnly = true;
                
                Info<< nl << "--> In mesh '" << globalMeshPrefix+"/"+caseName << " FOUND end time!" << endl;
                Info<< tab << "The 'startTime' is inside this mesh and 'onlyMapFieldsAtStartCase' option is selected," << nl
                    << tab << "hence ONLY MAPPING of final results to next mesh/meshes will be done!" << nl << endl;
            }
            else
            {
                Info<< nl << "--> In mesh '" << globalMeshPrefix+"/"+caseName 
                    << "' NOT FOUND end time folder of type: " << caseEndTimeFolderPath << nl
                    << "--> Despite 'startTime' is inside this mesh and 'onlyMapFieldsAtStartCase' option is selected, here a simulation will be run!" << nl << endl;
                    
                if(caseNamePrefix != "case")
                {
                    scalar oldStartTime = engineCycles.startTime();
                    engineCycles.startTime() = caseStartTime;
                    
                    Info<< nl << "--> Updated simulation startTime = " << engineCycles.startTime() << " [CAD] "
                    << "as the case has been restarted on a closed-manifold mesh," << nl
                    << tab << "hence there could be 'case' meshes not simulated inside the interval " << engineCycles.startTime() << " - " << oldStartTime << " [CAD]! <---" << endl;
                }
            }
        }
            
            
            
        //- 2) Check for "isFirstCaseWithTimeInsideMesh" (skip meshes where mapOnlyOperations have been detected)
        if
        (
            (engineCycles.startTime() > engineCycles.startTimes()[iMesh])
            &&
            (!isFirstCaseMapOnly)
        )
        {
            //- Start-time is in the middle of iMesh
            
            if(foundFirstCaseWithTimeInMesh)
            {
                Info<< nl << "--> Simulation startTime = " << engineCycles.startTime() << " [CAD] "
                        << "is in the middle of mesh at path '" << globalMeshPrefix+"/"+caseName
                        << "' but case to restart has ALREADY been FOUND! ---> This case will be regularly handled." << endl;  
            }
            else if(userStartTimeFolderExist || userStartTimeFolderInProc0Exist)
            {
                //- Actual case to simulate                
                isFirstCaseWithTimeInsideMesh = true;
                foundFirstCaseWithTimeInMesh = true;
                
                Info<< nl << "--> Simulation startTime = " << engineCycles.startTime() << " [CAD] "
                    << "is in the middle of mesh at path '" << globalMeshPrefix+"/"+caseName
                    << "' which is going to be simulated! <---" << endl;
                Info<< tab << "Skip the following actions for this mesh: " << nl
                    << tab << "cellMotionU copy" << nl 
                    << tab << "setFields" << nl
                    << tab << "setPressureLaplacian" << nl
                    << tab << "combustion initialization" << nl << endl;
                    
                if(caseNamePrefix != "case")
                {
                    scalar oldStartTime = engineCycles.startTime();
                    engineCycles.startTime() = caseStartTime;
                    
                    Info<< nl << "--> Updated simulation startTime = " << engineCycles.startTime() << " [CAD] "
                    << "as the case has been restarted on a closed-manifold mesh," << nl
                    << tab << "hence there could be 'case' meshes not simulated inside the interval " << engineCycles.startTime() << " - " << oldStartTime << " [CAD]! <---" << endl;
                }
            }
            else if(caseEndTimeFolderExist)
            {
                //- Mesh case "parallel" to actual case to restart,
                //  whose startTime < engineCycles.startTime() but 
                //  which has been already simulated ---> Skip it!
                skipToNextMesh = true;
                
                Info<< nl << "--> Simulation startTime = " << engineCycles.startTime() << " [CAD] "
                        << "is in the middle of mesh at path '" << globalMeshPrefix+"/"+caseName
                        << "' but this case has ALREADY been SIMULATED! <---" << endl;  
                        
                label nextMeshLabel = iMesh+1; 
                if(nextMeshLabel < engineCycles.nMeshes())
                {
                    word nextCaseName = engineCycles.meshNames()[nextMeshLabel]; 

                    Info<< tab << "Skip all operations and go to next mesh at path '" 
                        << globalMeshPrefix+"/"+nextCaseName << "'" << endl;
                }
                else
                {
                    Info<< tab << "WARNING!! -> Mesh at path '" 
                        << globalMeshPrefix+"/"+caseName << "' is the last mesh to simulate! Hence, simulation will be concluded."
                        << endl;
                }      
            }
            else
            {
                FatalErrorIn
                (
                    "runFullCycleCase.C/checkIsSpecialFirstCaseToRun.H"
                )   << tab << tab << "At simulation startTime = " << engineCycles.startTime() << " [CAD]," << nl
                    << tab << tab << "NOT FOUND startTime folder at both paths:" << nl
                    << tab << tab << "-->'" << userStartTimeFolderPath << "'" << nl
                    << tab << tab << "-->'" << userStartTimeFolderPathInProc0 << "'" << nl
                    << tab << tab << "OR" << nl
                    << tab << tab << "NOT FOUND endTime folder at path:" << nl
                    << tab << tab << "-->'" << caseEndTimeFolderPath << "'" << nl << nl
                    << tab << tab << "Please select an appropriate startTime" << nl
                    << tab << tab << "OR" << nl 
                    << tab << tab << "create the folder at startTime."
                    << abort(FatalError);
            }
        }
        
        
        
        //- 3) Check if iMesh needed to be skipped because already simulated and
        //     another mesh with same start-time needs to be re-started.
        if
        (
            (engineCycles.startTime() < (engineCycles.startTimes()[iMesh]+tol))
            &&
            (!isFirstCaseMapOnly)
        )
        {
            //- Start-time is = to iMesh start-time
            
            if(caseEndTimeFolderExist)
            {
                //- Mesh case "parallel" to actual case to restart,
                //  whose startTime = engineCycles.startTime() but 
                //  which has been already simulated ---> Skip it!
                skipToNextMesh = true;
                
                Info<< nl << "--> Simulation startTime = " << engineCycles.startTime() << " [CAD] "
                        << "belongs to mesh at path '" << globalMeshPrefix+"/"+caseName
                        << "' but this case has ALREADY been SIMULATED! <---" << endl;  
                        
                label nextMeshLabel = iMesh+1; 
                if(nextMeshLabel < engineCycles.nMeshes())
                {
                    word nextCaseName = engineCycles.meshNames()[nextMeshLabel]; 

                    Info<< tab << "Skip all operations and go to next mesh at path '" 
                        << globalMeshPrefix+"/"+nextCaseName << "'" << endl;
                }
                else
                {
                    Info<< tab << "WARNING!! -> Mesh at path '" 
                        << globalMeshPrefix+"/"+caseName << "' is the last mesh to simulate! Hence, simulation will be concluded."
                        << endl;
                }      
            }
        }
    }
    
    
    //- 4) Check if iMesh needed to be skipped because start-time is >= of iMesh end-time.
    if(engineCycles.startTime() > (engineCycles.endTimes()[iMesh]-tol))
    {
        //- Start-time is >= of the iMesh end-time

        //- ---> Skip it!
        skipToNextMesh = true;
        
        Info<< nl << "--> Simulation startTime = " << engineCycles.startTime() << " [CAD] "
                << "is GREATER or EQUAL to end-time of mesh at path '" << globalMeshPrefix+"/"+caseName
                << "' <---" << endl;  
                
        label nextMeshLabel = iMesh+1; 
        if(nextMeshLabel < engineCycles.nMeshes())
        {
            word nextCaseName = engineCycles.meshNames()[nextMeshLabel]; 

            Info<< tab << "Skip all operations and go to next mesh at path '" 
                << globalMeshPrefix+"/"+nextCaseName << "'" << endl;
        }
        else
        {
            Info<< tab << "WARNING!! -> Mesh at path '" 
                << globalMeshPrefix+"/"+caseName << "' is the last mesh to simulate! Hence, simulation will be concluded."
                << endl;
        }
    }
}

