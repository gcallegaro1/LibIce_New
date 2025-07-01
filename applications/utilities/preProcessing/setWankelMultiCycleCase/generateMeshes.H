if(createNewCases)
{

    {
        
        if(!setOnlySingleChambers)
        {
            string copyFiles = "cp " + fullGeometryCaseName + "/constant/engineGeometry " + caseToMerge + "/constant" ;
            runCommand(copyFiles, test);
            
            if(includeProtrusions)
            {
                string copyFiles = "cp " + fullGeometryCaseName + "/constant/engineGeometry " + caseProtrusion + "/constant" ;
                runCommand(copyFiles, test);
            }

            string cmdFullMeshGen = "createWankelEngineFullMesh -case " + fullGeometryCaseName + " > log.createWankelEngineFullMesh." + fullGeometryCaseName;
            runCommand(cmdFullMeshGen, test);
        }
        
        for(label i = 0; i < 3; i++)
        {

            scalar curOffset = i*360.0;

            string cmdFullMeshGen = "createWankelEngineMesh -case " + singleChamberCaseNames[i] 
                                    + " -offset " + Foam::name(curOffset) 
                                    +  " > log.createWankelEngineFullMesh." + singleChamberCaseNames[i];

            runCommand(cmdFullMeshGen, test);

        }

    }

    {

        // check meshes before motion

        if(!setOnlySingleChambers)
        {
            string checkMeshFull = "checkMesh -case " + fullGeometryCaseName + " -time " + Foam::name(startTime) + " > " + fullGeometryCaseName + ".checkMesh.log" ;
            runCommand(checkMeshFull, test);
        }
        
        for(label i = 0; i < 3; i++)
        {
            string checkMeshRot= "checkMesh -case " + singleChamberCaseNames[i] + " -time " + Foam::name(chamberStartTimes[i]) + " > " + singleChamberCaseNames[i] + ".checkMesh.log" ;
            runCommand(checkMeshRot, test);
        }


        // move meshes

        // set start times

        if(!setOnlySingleChambers)
        {
            string setStartTimeFull = "foamDictionary -entry startTime -set " + Foam::name(startTime) + " " + fullGeometryCaseName + "/system/controlDict";
            runCommand(setStartTimeFull, test);
        }
        
        for(label i = 0; i < 3; i++)
        {
            //string setStartTimeRot = "foamDictionary -entry startTime -set " + Foam::name(startTime) + " " + singleChamberCaseNames[i] + "/system/controlDict";
            string setStartTimeRot = "foamDictionary -entry startTime -set " + Foam::name(chamberStartTimes[i]) + " " + singleChamberCaseNames[i] + "/system/controlDict";
            runCommand(setStartTimeRot, test);
        }

        // set end times

        if(!setOnlySingleChambers)
        {
            string setEndTimeFull = "foamDictionary -entry endTime -set " + Foam::name(endTime) + " " + fullGeometryCaseName + "/system/controlDict";
            runCommand(setEndTimeFull, test);
        }
        
        for(label i = 0; i < 3; i++)
        {

            string setEndTimeRot = "foamDictionary -entry endTime -set " + Foam::name(endTime) + " " + singleChamberCaseNames[i] + "/system/controlDict";
            runCommand(setEndTimeRot, test);
        }

        // set writeInterval

        if(!setOnlySingleChambers)
        {
            string setWriteIntervalFull = "foamDictionary -entry writeInterval -set " + Foam::name(thetaResolution) + " " + fullGeometryCaseName + "/system/controlDict";
            runCommand(setWriteIntervalFull, test);
        }
        
        for(label i = 0; i < 3; i++)
        {

            string setWriteIntervalRot = "foamDictionary -entry writeInterval -set " + Foam::name(thetaResolution) + " " + singleChamberCaseNames[i] + "/system/controlDict";
            runCommand(setWriteIntervalRot, test);
        }

        // set time-step for mesh m,otion

        if(!setOnlySingleChambers)
        {
            string setDeltaTFull = "foamDictionary -entry deltaT -set " + Foam::name(deltaTForMeshMotion) + " " + fullGeometryCaseName + "/system/controlDict";
            runCommand(setDeltaTFull, test);
        }
        
        for(label i = 0; i < 3; i++)
        {

            string setDeltaTRot = "foamDictionary -entry deltaT -set " + Foam::name(deltaTForMeshMotion) + " " + singleChamberCaseNames[i] + "/system/controlDict";
            runCommand(setDeltaTRot, test);
        }

        // move meshes

        if(!setOnlySingleChambers)
        {

            Switch moveFullMesh(createCase.lookup("moveFullMesh"));

            if(moveFullMesh)
            {
                string moveFull = "moveEngineTopoMesh -case " + fullGeometryCaseName + " > " +  fullGeometryCaseName + ".move.log" ;
                runCommand(moveFull, test);
            }

        
            for(label i = 0; i < 3; i++)
            {

                string moveRot = "moveEngineTopoMesh -case " + singleChamberCaseNames[i] + " > " +  singleChamberCaseNames[i] + ".move.log" ;
                runCommand(moveRot, test);
            }

        }

    }

}
