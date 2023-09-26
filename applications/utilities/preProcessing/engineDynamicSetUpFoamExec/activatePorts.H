// * * * Activate ports if "portsActivePhases" is detected from "engineControlDict" dictionary

DynamicList<word> portsActivePhases(0);
    
//- Read from dictionary
if (engineControlDict.found("portsActivePhases"))
{
    List<word> readPhasesList(engineControlDict.lookup< List<word> >("portsActivePhases"));
    portsActivePhases.append(readPhasesList);
    
    label totalActivePhases = portsActivePhases.size();
    
    if(totalActivePhases > 0)
    {
        ports = true;
        
        //- Check for user input errors on engine phases
        forAll(portsActivePhases, phaseI)
        {
            word userDefPhase = portsActivePhases[phaseI];
            bool wrongName = true;
            
            forAll(enginePhaseName, enginePhaseI)
            {
                word phaseNameI = word(enginePhaseName.names[enginePhaseI]);
                if(userDefPhase == phaseNameI)
                {
                    wrongName = false;
                    break;
                }
            }
            
            if(wrongName)
            {
                DynamicList<word> availableEnginePhases(0);
                forAll(enginePhaseName, enginePhaseI)
                {
                    word phaseNameI = word(enginePhaseName.names[enginePhaseI]);
                    availableEnginePhases.append(phaseNameI);
                }
                
                FatalErrorIn
                (
                    "engineDynamicSetUpFoamExec.C"
                )   << "    --> User-specified phase '" << userDefPhase << "' is not a defined engine phase." << nl
                    << "        Please select among the following list of names: " << availableEnginePhases << nl
                    << abort(FatalError);
            }
        }
        
        Info << "--> Detected ports that need to be handled during the following " << totalActivePhases << " phases: " << portsActivePhases << endl;
    }
    else
    {
        Info << "--> No active phases for ports are detected: please remove 'portsActivePhases' list from engineControlDitc dictionary." << endl;
    }
}
