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

    if(!restartOnCombustion)
    {

        // check if EPO and map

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
                    string resetZFull = "setFields -case " + chamberName + " -dict system/" + resetZDicts[whichRotor[timei]] + " > " + fullGeometryCaseName  + ".setFields.log";
                    runCommand(resetZFull, test);
                }

                // fields remapping to the full chamber case
                
                if(!resetTime)
                {
                    string mapChamberToFull = fieldMapper + " -targetCellSet " + rotorCellZoneNames[whichRotorEPO[timei]] + " "  + chamberName+ " " + " -case " + fullGeometryCaseName  + " -sourceTime " + Foam::name(simulationTimes[nt+1]) + " > " + fullGeometryCaseName + ".remap.log";

                    runCommand(mapChamberToFull, test);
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

        string runFullChamber = "mpirun -np " + Foam::name(nCoresFullRotor) + " " + coldFlowSolver + " -parallel -case " + fullGeometryCaseName + " > " + fullGeometryCaseName + ".log." + Foam::name(nt+1) + "-" + Foam::name(simulationTimes.size());

        runCommand(runFullChamber, test);

        // reconstruct last time step

        string reconstructFullGeometryEndTime = "reconstructPar -case " + fullGeometryCaseName + " -time " + Foam::name(simulationTimes[nt+1])
                                            + " > " + fullGeometryCaseName + ".reconstruct." + Foam::name(simulationTimes[nt+1]) + ".log" ;
        runCommand(reconstructFullGeometryEndTime, test);

    }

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


            string runSingleChamber = "mpirun -np " + Foam::name(nCoresSingleChamber) + " " + combustionSolver + " -parallel -case " + chamberName + " > " + chamberName + ".log." + Foam::name(nt+1) + "-" + Foam::name(simulationTimes.size());

            runCommand(runSingleChamber, test);

            string reconstructSingleChamber = "reconstructPar -case " + chamberName + " -time " + Foam::name(simulationTimes[nt]) + ":"
                                            + Foam::name(simulationTimes[nt]+(EPO+1080-IPC))
                                            + " > " + chamberName + ".reconstruct." + Foam::name(simulationTimes[nt]) + ".log" ;

            runCommand(reconstructSingleChamber, test);

            /*
            // fields remapping to the full chamber case

            string mapChamberToFull = fieldMapper + " -targetCellSet " + rotorCellZoneNames[whichRotor[timei]] + " "  + chamberName+ " " + " -case " + fullGeometryCaseName  + " -sourceTime " + Foam::name(simulationTimes[nt+1]) + " > " + fullGeometryCaseName + ".remap.log";

            runCommand(mapChamberToFull, test);

            // reset mixture fraction in the full chamber

            string resetZFull = "setFields -case " + fullGeometryCaseName + " -dict " + resetZDicts[whichRotor[timei]] + " > " + fullGeometryCaseName  + ".setFields.log";
            runCommand(resetZFull, test);

            string decomposeFullChamber =
                                            "decomposePar -case "
                                            +
                                            fullGeometryCaseName
                                            +
                                            " -time "
                                            + Foam::name(simulationTimes[nt+1])
                                            +
                                            " -fields";

            runCommand(decomposeFullChamber, test);
            */
        }

    }

    /*
        EPO check:

        - reset fields in single chamber (including Z)
        - map from single chamber to full geometry
    */

/*
    forAll(EPOTimes, timei)
    {
        if(simulationTimes[nt+1] == EPOTimes[timei])
        {

            Info << "**************************************************" << endl;

            Info << "EPO time " << simulationTimes[nt+1] << endl;

            word chamberName = singleChamberCaseNames[whichRotorEPO[timei]];

            string setStartTime =
                                    "foamDictionary -entry startTime -set "
                                    +
                                    Foam::name(simulationTimes[nt+1])
                                    + " " + chamberName + "/system/controlDict";

            runCommand(setStartTime, test);

            string setStartTimeFull =
                                    "foamDictionary -entry startTime -set "
                                    +
                                    Foam::name(simulationTimes[nt+1])
                                    + " " + fullGeometryCaseName + "/system/controlDict";

            runCommand(setStartTimeFull, test);

            // reset chamber fields at EPO if required

            forAll(resetEPCTimes, timei)
            {
                if(simulationTimes[nt+1] == resetEPCTimes[timei])
                {
                    string resetChamber = "setFields -case " + chamberName + " -dict " + resetEPCDicts[timei] + " > " + chamberName  + ".resetFields.log";
                    runCommand(resetChamber, test);
                }
            }

            // reset mixture fraction in the single chamber

            {
                string resetZFull = "setFields -case " + chamberName + " -dict " + resetZDicts[whichRotor[timei]] + " > " + fullGeometryCaseName  + ".setFields.log";
                runCommand(resetZFull, test);
            }

            // fields remapping to the full chamber case

            string mapChamberToFull = fieldMapper + " -targetCellSet " + rotorCellZoneNames[whichRotorEPO[timei]] + " "  + chamberName+ " " + " -case " + fullGeometryCaseName  + " -sourceTime " + Foam::name(simulationTimes[nt+1]) + " > " + fullGeometryCaseName + ".remap.log";

            runCommand(mapChamberToFull, test);

            string decomposeFullChamber =
                                            "decomposePar -case "
                                            +
                                            fullGeometryCaseName
                                            +
                                            " -time "
                                            + Foam::name(simulationTimes[nt+1])
                                            +
                                            " -fields";

            runCommand(decomposeFullChamber, test);

        }
    }
*/

    firstCase = false;

}
