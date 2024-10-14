// * * * Check if combustion solver is active and create fields at combustionSolverStart times * * * //

if(combustionEnabled)
{
    scalar tol = 0.001;
    
    wordList casesNamesPrefix = engineCycles.meshNamesPrefix();
    word globalMeshPrefix = engineCycles.curCyclePrefixPath();
    
    label totCasesWithCombustionOn = 0;
    
    forAll(casesNamesPrefix, caseI)
    {
        word casePrefixI = casesNamesPrefix[caseI];
        
        scalar caseIStartTime = engineCycles.startTimes()[caseI];
        scalar caseIEndTime = engineCycles.endTimes()[caseI];
        
        word caseIName = engineCycles.meshNames()[caseI];                            
        caseIName = globalMeshPrefix+"/"+caseIName;
        
        //- Check combustion only on meshes including the
        //  combustion chamber
        if(casePrefixI == "case")
        {
            if
            (           
                caseIStartTime > (combustionSolverStart-tol)
                &&
                caseIEndTime < (combustionSolverStop+tol)
            )
            {

                combustionSolverOn[caseI] = true;
                
                totCasesWithCombustionOn++;
                
                //----- Check if during previous case with same prefix the combustion solver was off.
                //      It handles also restarts, because it search also before 
                //      the 1st available mesh
                //Info << "--> Checking if combustion solver was active also during previous mesh of case: " << caseIName << endl;
            
                bool foundPrevMesh = false;
                word prevMeshName = "none";
                scalar prevMeshStartTime = GREAT;
                scalar prevMeshMaxDuration = SMALL;
                scalar prevMeshEndTime = GREAT;

                //- Get start/end times of previous mesh of type "case" with respect to current mesh caseIStartTime
                engineCycles.getPreviousMeshType
                                (
                                    caseIStartTime,
                                    globalMeshPrefix,
                                    "case",
                                    foundPrevMesh,
                                    prevMeshName,
                                    prevMeshStartTime,
                                    prevMeshMaxDuration,
                                    prevMeshEndTime
                                );
                
                if(foundPrevMesh)
                {
                    if
                    (           
                        prevMeshStartTime > (combustionSolverStart-tol)
                        &&
                        prevMeshEndTime < (combustionSolverStop+tol)
                    )
                    {
                        //Info << "--> Found previous mesh called '" << prevMeshName << "' where combustion solver was ACTIVE BEFORE starting current simulation!" << endl;
                        
                        combustionSolverWasOff[caseI] = false;
                    }
                    else
                    {
                        //Info << "--> Found previous mesh called '" << prevMeshName << "', but here the combustion solver was NOT active before starting current simulation." << endl;
                    }
                }
            }
        }
    }
    
    
    //- Outputs
    
    Info << "--> Combustion solver " << combustionSolverName << " is active on the following n." << totCasesWithCombustionOn << " cases at path '" << globalMeshPrefix << "':" << nl << endl;
    
    forAll(combustionSolverOn, caseI)
    {
        word caseIName = engineCycles.meshNames()[caseI];
        
        if(combustionSolverOn[caseI])
        {
            Info << tab << caseIName << ", where, in previous mesh the combustion solver was ";
            
            if(combustionSolverWasOff[caseI])
            {
                Info << "OFF";
            }
            else
            {
                Info << "ON";
            }
            
            Info << endl;
        }
    }
    
    Info << endl;
    Info << "--------------------------------" << endl;
}
