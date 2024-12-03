// ****** COMPARE start/end times between current mesh and target case for mesh
//        and update the following lists:
//        -) modifyTCNames
//        -) newTCStartTimes
//        -) newTCEndTimes

scalar tol = 0.001;

if(meshStartTime < targetCaseIStartTime)
{
    if(meshEndTime > (targetCaseIStartTime - tol))
    {
        //- MeshI needs to be merged with target caseI
        foundCompatibleTargetCase = true;
        compatibleTC[caseI] = true;
        modifyTCNames[caseI] = true;
        
        if(meshEndTime > targetCaseIEndTime)
        {
            //- Both start/end times need to be updated.            
            newTCStartTimes[caseI] = meshStartTime;
            newTCEndTimes[caseI] = meshEndTime;
        }
        else
        {
            //meshEndTime <= targetCaseIEndTime
                        
            //- Only start time needs to be updated.
            newTCStartTimes[caseI] = meshStartTime;            
        }
    }
    else
    {
        //meshEndTime < targetCaseIStartTime
        
        //- NOT compatible target caseI with current meshI
    }
}
else
{
    //meshStartTime >= targetCaseIStartTime
    
    if(meshStartTime > targetCaseIEndTime)
    {
        //- NOT compatible target caseI with current meshI
    }
    else
    {
        //meshStartTime <= targetCaseIEndTime
        
        //- MeshI needs to be merged with target caseI
        foundCompatibleTargetCase = true;
        compatibleTC[caseI] = true;
        
        if(meshEndTime > targetCaseIEndTime)
        {
            //- Only end time needs to be updated.
            modifyTCNames[caseI] = true;
            newTCEndTimes[caseI] = meshEndTime;
        }
        else
        {
            //meshEndTime <= targetCaseIEndTime
            
            //- NO modifications to target start/end times
            //  as the mesh will be simply merged inside the target.
        }
    }
}


//         1) meshStart < caseStartTime
//              --> Se meshEnd >= caseStartTime -> questa mesh va unita a quella letta
//                      -> Se meshEnd > caseEndTime --> rinomino cartella in "case_meshStart_meshEnd"
//                      -> Se meshEnd <= caseEndTime --> rinomino cartella in "case_meshStart_caseEndTime"
//              --> Se meshEnd < caseStartTime -> questa mesh è separata da quella letta --> verificare non ci siano altre cartelle "case"
//                          prima di creare la nuova cartella "case_meshStart_meshEnd" (caso separato perchè non in continuità).
//            
//         2) meshStart >= caseStartTime
//              --> Se meshStart > caseEndTime -> questa mesh è separata da quella letta --> verificare non ci siano altre cartelle "case"
//                          prima di creare la nuova cartella "case_meshStart_meshEnd" (caso separato perchè non in continuità).
//              --> Se meshStart <= caseEndTime -> questa mesh va unita a quella letta
//                      -> Se meshEnd > caseEndTime --> rinomino cartella in "case_caseStartTime_meshEnd"
//                      -> Se meshEnd <= caseEndTime --> ok


