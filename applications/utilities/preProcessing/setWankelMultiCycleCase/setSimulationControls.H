dictionary simulControls(engineSetup.subDict("simulationControls"));
label nCoresFullRotor(readLabel(simulControls.lookup("nCoresFullRotor")));
label nCoresSingleChamber(readLabel(simulControls.lookup("nCoresSingleChamber")));

Switch decomposeDomains(simulControls.lookup("decomposeDomains"));

if(decomposeDomains)
{

    scalar endTime = startTime + 1080. * nCycles;

    if(!setOnlySingleChambers)
    {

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
                                        + Foam::name(startTime)
                                        + ":"
                                        + Foam::name(endTime) + " > " + fullGeometryCaseName + ".decompose.log";

        runCommand(decomposeFullChamber, test);

    }

    for(label nc = 0; nc < 3; nc++)
    {

        string copyMeshAtStartTime = "cp -r " + singleChamberCaseNames[nc] + "/constant/polyMesh " + singleChamberCaseNames[nc] + "/" + Foam::name(chamberStartTimes[nc]);

        runCommand(copyMeshAtStartTime, test);
        
        forAll(IPCTimes, nipci)
        {
            if((whichRotor[nipci] == nc) && (IPCTimes[nipci] != chamberStartTimes[nc]))
            {
                string copyMeshAtStartTime = "cp -r " + singleChamberCaseNames[nc] + "/constant/polyMesh " + singleChamberCaseNames[nc] + "/" + Foam::name(IPCTimes[nipci]);
                runCommand(copyMeshAtStartTime, test);                
                
                // copy processor meshes
                
                for(label np = 0; np < nCoresSingleChamber; np++)
                {
                    string copyProcMeshAtStartTime = "cp -r " + singleChamberCaseNames[nc] + "/processor" + Foam::name(np) + "/constant/polyMesh " + singleChamberCaseNames[nc] + "/processor" + Foam::name(np) + "/" + Foam::name(IPCTimes[nipci]);
                    runCommand(copyProcMeshAtStartTime, test);                
                    
                }
                
            }
        }    
        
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
                                        + Foam::name(startTime)
                                        + ":"
                                        + Foam::name(endTime) + " > " + singleChamberCaseNames[nc] + ".decompose.log";

        runCommand(decomposeSingleChamber, test);

        forAll(IPCTimes, nipci)
        {
            if((whichRotor[nipci] == nc) && (IPCTimes[nipci] != chamberStartTimes[nc]))
            {
                // copy processor meshes
                
                for(label np = 0; np < nCoresSingleChamber; np++)
                {
                    string copyProcMeshAtStartTime = "cp -r " + singleChamberCaseNames[nc] + "/processor" + Foam::name(np) + "/constant/polyMesh " + singleChamberCaseNames[nc] + "/processor" + Foam::name(np) + "/" + Foam::name(IPCTimes[nipci]);
                    runCommand(copyProcMeshAtStartTime, test);                
                    
                }
                
            }
        }    


    }

}
