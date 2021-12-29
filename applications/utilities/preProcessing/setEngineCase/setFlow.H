    Switch initializeFlow(engineSetup.lookup("initializeFlow"));
    
    if(initializeFlow)
    {
                
        dictionary initializeFlowDict(engineSetup.subDict("initializeFlowData"));
        word initializeFlowUtility(initializeFlowDict.lookup("utility"));
        
        if(initializeFlowUtility == "setEngineFlowAndSwirl" || initializeFlowUtility == "engineSwirl")
        {
            fileName fileTemplatePath(createCaseDict.lookup("templateCasePath"));
        
            word dictionaryForFlowFieldReset(initializeFlowDict.lookup("dictionaryForFlowFieldReset"));
            
            string copyChangeDictionary = "cp " + fileTemplatePath + "/system/" + dictionaryForFlowFieldReset + " " + caseName + "/";
        
            label iRun0 = runCommand(copyChangeDictionary, test);
            
            string resetFlowField = "changeDictionary -case " + caseName + " -dict " + dictionaryForFlowFieldReset +  " > " + caseName + ".changeDictionary.log";
            logFileNames.append(caseName + ".changeDictionary.log");

            label iRun1 = runCommand(resetFlowField, test);
                
            string removeMut = "rm " + caseName + "/" + Foam::name(IVC) + "/mut";
            
            label iRun2 = runCommand(removeMut, test, false);                       
            
            Info << "Assuming initial flow from swirl/tumble number" << endl;
            
            string setFlow = initializeFlowUtility + " -case " + caseName +  " > " + caseName + "." + initializeFlowUtility + ".log";
            logFileNames.append(caseName + "." + initializeFlowUtility + ".log");
                        
            label iRun3 = runCommand(setFlow, test);

        }
        
    }
    
    
