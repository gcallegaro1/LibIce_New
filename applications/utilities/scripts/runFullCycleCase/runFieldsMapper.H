// ****** RUN fields mapper utility

scalar tol = 0.001;

wordList targetCasesNames = engineCycles.meshNamesTargetMap()[iMesh];
bool mappingToSubset = engineCycles.meshNamesToMapToSubset()[iMesh];
DynamicList< DynamicList<word> > targetSubsetNames = engineCycles.targetSubsetNames()[iMesh];

//- Handle mapping from iCycle to iCycle+1
word globalMeshPrefixTarget = globalMeshPrefix;
label lastMeshIndex = engineCycles.nMeshes() - 1;
bool mappingToNextCycle = false;
scalar startTimeNextCycle = engineCycles.cycleStartTime();

if
(
    (caseEndTime < engineCycles.cycleEndTime()+tol)
    &&
    (caseEndTime > engineCycles.cycleEndTime()-tol)
)
{
    label nextCycle = iCycle + 1;
    
    if(nextCycle <= engineCycles.nCycleEndTime())
    {
        mappingToNextCycle = true;
        globalMeshPrefixTarget = engineCycles.cycleIPrefixPath() + Foam::name(nextCycle);
        
        Info << "--> Mapping from " << globalMeshPrefix << " to " << globalMeshPrefixTarget << " because current cycle is completed!" << endl;
    }
    else
    {
        Info<< "--> This is a last case of the full-cycle simulation (nCycle = " << iCycle << ", endTime = " << caseEndTime << " [CAD]):" << nl 
            << tab << "NO MAPPING IS NEEDED!" << endl;
    }
}




Info << "--> Mapping results of case: " << caseName << " to " << targetCasesNames.size() << " target meshes." << endl;

if(mappingToSubset)
{
    Info << "--> Mapping will involve subsets!";
    
    forAll(targetCasesNames, caseI)
    {
        Info<< nl << tab << "for target '" << targetCasesNames[caseI]
            << "' n." << targetSubsetNames[caseI].size() << " subsets";
    }
    
    Info << endl;
}

forAll(targetCasesNames, caseI)
{
    DynamicList<word> targetSubsetNamesCaseI(0);
    
    if(mappingToSubset)
    {
        if(targetSubsetNames[caseI].size() > 0)
        {
            forAll(targetSubsetNames[caseI], subSetI)
            {
                targetSubsetNamesCaseI.append(targetSubsetNames[caseI][subSetI]);
            }
        }
        else
        {
            targetSubsetNamesCaseI.append("none");
        }
    }
    else
    {
        targetSubsetNamesCaseI.append("none");
    }
    
    string mapCmd = "";
    
    forAll(targetSubsetNamesCaseI, subsetI)
    {
        word targetCaseI = targetCasesNames[caseI];
        targetCaseI = globalMeshPrefixTarget+"/"+targetCaseI;
        
        word startTimeName = Foam::name(caseStartTime);
        word endTimeName = Foam::name(caseEndTime);
        
        Info << tab << "Mapping from source case: " << caseName << " to target case: " << targetCaseI << endl;

        string cmd = "";
            
        cmd = fieldMapperName;
        cmd += " "+caseName;
        cmd += " -sourceTime "+endTimeName;
        cmd += " -case "+targetCaseI;
        
        if(mappingToSubset)
        {
            cmd += " -targetCellSet "+targetSubsetNamesCaseI[subsetI];
        }
        
        if(forceLagrangianInMapping) //(CHECK IF DEPRECATED ENTRY! It is available ONLY in LibICE-2.2.x) <------
        {
            cmd += " -forceLagrangian";
        }
        
        cmd += " -mapMethod "; 
        cmd += mapMethod;
        mapCmd = cmd;
        cmd += " > "+targetCaseI+"/"+fieldMapperName+"_from_";
        
        if(mappingToNextCycle)
        {
            cmd += globalMeshPrefix+"_";
        }
        
        cmd += caseNamePrefix+"_"+startTimeName;
        
        if(mappingToSubset)
        {
            cmd += "_subset_"+targetSubsetNamesCaseI[subsetI];
        }
        
        cmd += ".log";
        
        if(conservativeMapping)
        {
            string createHMapSource = "createHMap -case " + caseName + " > " + caseName + "/createHMap.log";
            label createHSource = engineCycles.runCommand(createHMapSource, writeOnlyCommands, verbose);

            if(createHSource != 0)
            {
                Info<< "Error, solver aborted at "
                    << createHMapSource << " aborted" << endl;
                return 1;
            }        
            
            string createHMapTarget = "createHMap -case " + targetCaseI + " > " + targetCaseI + "/createHMap.log";            
            label createHTarget = engineCycles.runCommand(createHMapTarget, writeOnlyCommands, verbose);

            if(createHTarget != 0)
            {
                Info<< "Error, solver aborted at "
                    << createHMapTarget << " aborted" << endl;
                return 1;
            }        

        }
        
        label iMap = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);

        if(iMap != 0)
        {
            Info<< "Error, solver aborted at "
                << cmd << " aborted" << endl;
            return 1;
        }        

        if(conservativeMapping)
        {
            string createTFromHTarget = "createTFromH";
            createTFromHTarget += " -case "+targetCaseI;
            
            if(mappingToSubset)
            {
                createTFromHTarget += " -cellSet "+targetSubsetNamesCaseI[subsetI];
            }
            
            createTFromHTarget += " > "+targetCaseI+"/createTFromH";
            
            if(mappingToSubset)
            {
                createTFromHTarget += "_subset_"+targetSubsetNamesCaseI[subsetI];
            }
            
            createTFromHTarget += ".log";
                 
            label createTTarget = engineCycles.runCommand(createTFromHTarget, writeOnlyCommands, verbose);

            if(createTTarget != 0)
            {
                Info<< "Error, solver aborted at "
                    << createTFromHTarget << " aborted" << endl;
                return 1;
            }        

        }


        /*
        else
        {
            // run conservative mapping
            string sourceString = caseName;
            string targetString = targetCaseI;
            string mapperString = cmd;
            
            string cfmCmd = "mapConservativeEngineFields " + sourceString + " " + targetString + " '" + mapperString + "' ";


            cfmCmd += " > "+targetCaseI+"/mapConservativeEngineFields_from_";
            
            if(mappingToNextCycle)
            {
                cfmCmd += globalMeshPrefix+"_";
            }
            
            cfmCmd += caseNamePrefix+"_"+startTimeName;
            
            if(mappingToSubset)
            {
                cfmCmd += "_subset_"+targetSubsetNamesCaseI[subsetI];
            }
            
            cfmCmd += ".log";
            

            
            label iMap = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);

            if(iMap != 0)
            {
                Info<< "Error, solver aborted at "
                    << cmd << " aborted" << endl;
                return 1;
            }        
            
        }
        */

    }
}



//- Check if 'uniform' folder needs to be copied to 
//  each target case.
if(combustionSolverOn[iMesh])
{
    #include "copyUniformFolder.H"
}


//- If needed to map finite area, do it here!

