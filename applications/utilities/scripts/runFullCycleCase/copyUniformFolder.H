// * * Copy "uniform" folder to allow ignition solver restart

string cmd;

wordList targetCasesNames = engineCycles.meshNamesTargetMap()[iMesh];

forAll(targetCasesNames, caseI)
{
    word targetCaseI = targetCasesNames[caseI];
    targetCaseI = globalMeshPrefixTarget+"/"+targetCaseI;
        
    //- Check if target mesh for mapping starts with prefix "case"
    bool isACaseWithPiston = engineCycles.startsWithPrefix
                                            (
                                                targetCaseI, 
                                                "case"
                                            );
                                
    if(isACaseWithPiston)
    {
        word startTimeName = Foam::name(caseStartTime);
        word endTimeName = Foam::name(caseEndTime);  
    
        Info << "--> Copy 'uniform' folder from source case: " << caseName << " to target case: " << targetCaseI << endl;

        cmd = "cp -r "+caseName+"/"+endTimeName+"/uniform ";
        cmd += targetCaseI+"/"+endTimeName+"/uniform";

        label copyUniform = engineCycles.runCommand(cmd, writeOnlyCommands);   
        if(copyUniform != 0)
        {
            Info<< "Error, solver aborted at "
                << cmd << " aborted" << endl;
            return 1;
        }
    }
}

