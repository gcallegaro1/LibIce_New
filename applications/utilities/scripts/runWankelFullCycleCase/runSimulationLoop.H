/*
string setCoresFullChamber =
                            "foamDictionary -entry numberOfSubdomains -set "
                            +
                            Foam::name(nCoresFullRotor)
                            + " " + fullGeometryCaseName + "/system/decomposeParDict";

runCommand(setCoresFullChamber, test);

string decomposeFullChamber =
                                "decomposePar -case "
                                +
                                fullGeometryCaseName
                                +
                                " -time "
                                + Foam::name(simulationTimes[0])
                                + ":"
                                + Foam::name(simulationTimes[simulationTimes.size()-1]) + " > " + fullGeometryCaseName + ".decompose.log";

runCommand(decomposeFullChamber, test);

for(label nc = 0; nc < 3; nc++)
{

    string setCoresSingleChamber =
                                "foamDictionary -entry numberOfSubdomains -set "
                                +
                                Foam::name(nCoresSingleChamber)
                                + " " + singleChamberCaseNames[nc] + "/system/decomposeParDict";

    runCommand(setCoresSingleChamber, test);

    string decomposeSingleChamber =
                                    "decomposePar -case "
                                    +
                                    singleChamberCaseNames[nc]
                                    +
                                    " -time "
                                    + Foam::name(simulationTimes[0])
                                    + ":"
                                    + Foam::name(simulationTimes[simulationTimes.size()-1]) + " > " + fullGeometryCaseName + ".decompose.log";

    runCommand(decomposeSingleChamber, test);

}
*/

bool firstCase = true;
label curSimulationIndex = 0;

for(label nt = 0; nt < simulationTimes.size() - 1; nt++)
{

    forAll(IPCTimes, timei)
    {
        if(simulationTimes[nt] == IPCTimes[timei])
        {
            if(restartOnCombustion && firstCase)
            {
                restartOnCombustion = true;
            }
            else
            {
                restartOnCombustion = false;
            }
        }
    }
    
    if(restartOnCombustion)
    {
        Info << "nt = " << nt << ", restart on combustion is: TRUE" << endl;
    }
    else
    {
        Info << "nt = " << nt << ", restart on combustion is: FALSE" << endl;    
    }

    if(!restartOnCombustion)
    {

        // check if EPO and map

        Info << "simulation time = " << simulationTimes[nt] << ", EPO = " << min(EPOTimes) << endl;     
        
        forAll(EPOTimes, timei)
        {
                       
            if(simulationTimes[nt] == EPOTimes[timei])
            {

                Info << "**************************************************" << endl;

                Info << "EPO time " << simulationTimes[nt] << endl;

                word chamberName = singleChamberCaseNames[whichRotorEPO[timei]];

                string setStartTime =
                                        "foamDictionary -entry startTime -set "
                                        +
                                        Foam::name(simulationTimes[nt])
                                        + " " + chamberName + "/system/controlDict";

                runCommand(setStartTime, test);

                string setStartTimeFull =
                                        "foamDictionary -entry startTime -set "
                                        +
                                        Foam::name(simulationTimes[nt])
                                        + " " + fullGeometryCaseName + "/system/controlDict";

                runCommand(setStartTimeFull, test);

                // reset chamber fields at EPO if required
                
                Switch resetTime(false);
                
                forAll(resetEPCTimes, timei)
                {
                    if(simulationTimes[nt] == resetEPCTimes[timei])
                    {
                        resetTime = true;
                        string resetFullChamber = "setFields -case " + fullGeometryCaseName + " -dict system/" + resetEPCDicts[timei] + " > " + chamberName  + ".resetFields.log";
                        runCommand(resetFullChamber, test);

                        //string resetChamber = "setFields -case " + chamberName + " -dict system/" + resetEPCDicts[timei] + " > " + chamberName  + ".resetFields.log";
                        //runCommand(resetChamber, test);
                    }
                }

                // reset mixture fraction in the single chamber

                {
                    //string resetZFull = "setFields -case " + fullGeometryCaseName + " -dict system/" + resetZDicts[whichRotor[timei]] + " > " + fullGeometryCaseName  + ".setFields.log";
                    //runCommand(resetZFull, test);
                }

                // fields remapping to the full chamber case
                
                if
                (
                    !resetTime
                )
                {
                    if(simulationTimes[nt] != startTime0)
                    {
                        string mapChamberToFull = fieldMapper + " -targetCellSet " + rotorCellZoneNames[whichRotorEPO[timei]] + " "  + chamberName+ " " + " -case " + fullGeometryCaseName  + " -sourceTime " + Foam::name(simulationTimes[nt]) + " > " + fullGeometryCaseName + ".remap.log";

                        runCommand(mapChamberToFull, test);
                        
                        forAll(additionalTargetSets, tsi)
                        {
                            word curSet = additionalTargetSets[tsi];

                            string mapChamberToFull = fieldMapper + " -targetCellSet " + curSet + " "  + chamberName+ " " + " -case " + fullGeometryCaseName  + " -sourceTime " + Foam::name(simulationTimes[nt]) + " > " + fullGeometryCaseName + "." + curSet + ".remap.log";


                        }
                        
                    }
                }
		
		// reset mixture fraction in the full geometry case
                {
                    string resetZFull = "setFields -case " + fullGeometryCaseName + " -dict system/" + resetZDicts[whichRotor[timei]] + " > " + fullGeometryCaseName  + ".setFields.log";
                    runCommand(resetZFull, test);
                }


                // clean strange files
                string removeUnmappedFields = "rm " + fullGeometryCaseName + "/" + Foam::name(simulationTimes[nt])  + "/*.unmapped.*";
                if(!test)
                {
                    system(removeUnmappedFields);
                }
                string removePhi = "rm " + fullGeometryCaseName + "/" + Foam::name(simulationTimes[nt])  + "/phi";
                if(!test)
                {
                    system(removePhi);
                }
                string removeMeshPhi = "rm " + fullGeometryCaseName + "/" + Foam::name(simulationTimes[nt])  + "/meshPhi";
                if(!test)
                {
                    system(removeMeshPhi);
                }
                string decomposeFullChamber =
                                                "decomposePar -case "
                                                +
                                                fullGeometryCaseName
                                                +

                                                " -time "
                                                + Foam::name(simulationTimes[nt])
                                                +
                                                " -fields";

                runCommand(decomposeFullChamber, test);

            }
        }


        if(!restartOnCombustion)
        {

            Info << "**************************************************" << endl;

            Info << "Running cold flow from: " << simulationTimes[nt] << " to : " << simulationTimes[nt+1] << endl;


            // set start, endTime and deltaT, full geometry

            string setStartTime =
                                        "foamDictionary -entry startTime -set "
                                        +
                                        Foam::name(simulationTimes[nt])
                                        + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setStartTime, test);


            string setEndTime =
                                        "foamDictionary -entry endTime -set "
                                        +
                                        Foam::name(simulationTimes[nt+1])
                                        + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setEndTime, test);

            string setDeltaT =
                                        "foamDictionary -entry deltaT -set "
                                        +
                                        Foam::name(deltaTFullRotor)
                                        + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setDeltaT, test);

            string setWriteInterval =
                                        "foamDictionary -entry writeInterval -set "
                                        +
                                        Foam::name(writeIntervalFullRotor)
                                        + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setWriteInterval, test);


            // run case:
                    
            string rmRho = "rm " +  fullGeometryCaseName + "/processor*/*/rho" ;       
            if(!test)
            {            
                system(rmRho);
            }
            
            string rmRhoSerial = "rm " +  fullGeometryCaseName + "/*/rho" ;       
            if(!test)
            {
                system(rmRhoSerial);
            }

            string runFullChamber = "mpirun -np " + Foam::name(nCoresFullRotor) + " " + coldFlowSolver + " -parallel -case " + fullGeometryCaseName + " > " + fullGeometryCaseName + ".log." + Foam::name(nt+1) + "-" + Foam::name(simulationTimes.size());

            runCommand(runFullChamber, test);

            // reconstruct last time step

            string reconstructFullGeometryEndTime = "reconstructPar -case " + fullGeometryCaseName + " -time " + Foam::name(simulationTimes[nt+1])
                                                + " > " + fullGeometryCaseName + ".reconstruct." + Foam::name(simulationTimes[nt+1]) + ".log" ;
            runCommand(reconstructFullGeometryEndTime, test);
    
        }

    }

    Info << "IPC check, nt = " << nt << ", simulationTime = " << simulationTimes[nt] << endl;

    /*
        IPC check:

        - map from full geometry to chamber
        - simulate combustion in chamber
        - reconstruct the chamber case
    */

    forAll(IPCTimes, timei)
    {
        if(simulationTimes[nt] == IPCTimes[timei])
        {

            Info << "**************************************************" << endl;

            Info << "Simulation is at = " << simulationTimes[nt] << ", rotor is : " << whichRotor[timei] << endl;

            Info << "Running chamber simulation from: " << simulationTimes[nt] << " to : " << simulationTimes[nt]+(EPO+1080-IPC) << endl;

            string setStartTimeEPO =
                                    "foamDictionary -entry startTime -set "
                                    +
                                    Foam::name(simulationTimes[nt])
                                    + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setStartTimeEPO, test);

            // map fields from full geometry to single chamber

            word chamberName = singleChamberCaseNames[whichRotor[timei]];

            // set start, endTime and deltaT, single chamber

            string setStartTime =
                                    "foamDictionary -entry startTime -set "
                                    +
                                    Foam::name(simulationTimes[nt])
                                    + " " + chamberName + "/system/controlDict";

            runCommand(setStartTime, test);


            string setEndTime =
                                "foamDictionary -entry endTime -set "
                                +
                                Foam::name(simulationTimes[nt]+(EPO+1080-IPC))
                                + " " + chamberName + "/system/controlDict";

            runCommand(setEndTime, test);

            string setDeltaT =
                                        "foamDictionary -entry deltaT -set "
                                        +
                                        Foam::name(deltaTChamber)
                                        + " " + chamberName + "/system/controlDict";

            runCommand(setDeltaT, test);

            string setWriteInterval =
                                        "foamDictionary -entry writeInterval -set "
                                        +
                                        Foam::name(writeIntervalChamber)
                                        + " " + chamberName + "/system/controlDict";

            runCommand(setWriteInterval, test);

            string mapFields = fieldMapper + " " + fullGeometryCaseName + " " + " -case " + chamberName + " -sourceTime " + Foam::name(IPCTimes[timei]) + " > " + chamberName + ".map.log";

            runCommand(mapFields, test);

            if(initializeChamberComposition)
            {
                string setTabulatedFields = compositionInitializer + " -case " + chamberName
                                                + " > " + chamberName + ".initY.log" ;

                runCommand(setTabulatedFields, test);

            }
       

            string decomposeSingleChamber =
                                            "decomposePar -case "
                                            +
                                            chamberName
                                            +
                                            " -time "
                                            + Foam::name(IPCTimes[timei])
                                            + " -fields";

            runCommand(decomposeSingleChamber, test);
            
            
            // set combustion parameters
            if(setCombustionControls)
            {
                
                //scalar curSA = SATimes[whichRotor[timei]]; 
                scalar curSA = simulationTimes[nt] + sparkAdvance - IPC;
                
                for(label nsp = 0; nsp < nSparks; nsp++)
                {                    
                    string setSpark = "foamDictionary " + chamberName + "/constant/combustionProperties -entry ignitionStart" + Foam::name(nsp) + " -set " + Foam::name(curSA);
                    runCommand(setSpark, test);                
                }
                
            }

            string runSingleChamber = "mpirun -np " + Foam::name(nCoresSingleChamber) + " " + combustionSolver + " -parallel -case " + chamberName + " > " + chamberName + ".log." + Foam::name(nt+1) + "-" + Foam::name(simulationTimes.size());

            runCommand(runSingleChamber, test);
            
            /*
            string reconstructSingleChamber = "reconstructPar -case " + chamberName + " -time " + Foam::name(simulationTimes[nt]) + ":"
                                            + Foam::name(simulationTimes[nt]+(EPO+1080-IPC))
                                            + " > " + chamberName + ".reconstruct." + Foam::name(simulationTimes[nt]) + ".log" ;

            runCommand(reconstructSingleChamber, test);
            */

            string reconstructSingleChamberStart = "reconstructPar -case " + chamberName + " -time " + Foam::name(simulationTimes[nt]) 
                                            + " > " + chamberName + ".reconstruct." + Foam::name(simulationTimes[nt]) + ".log.start" ;

            runCommand(reconstructSingleChamberStart, test);

            string reconstructSingleChamberEnd = "reconstructPar -case " + chamberName + " -time "  + Foam::name(simulationTimes[nt]+(EPO+1080-IPC))
                                            + " > " + chamberName + ".reconstruct." + Foam::name(simulationTimes[nt]) + ".log.end" ;

            runCommand(reconstructSingleChamberEnd, test);
            
        }

    }

    firstCase = false;

}
