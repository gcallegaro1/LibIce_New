dictionary CSM(engineSetup.subDict("caseSetupAndMeshGeneration"));

scalar startTime0 = readScalar(CSM.lookup("startTime"));
label nCycles = readLabel(CSM.lookup("nCycles"));

scalar endTime0 = startTime0 + 1080. * nCycles;

scalar IPC = readScalar(engineSetup.lookup("IPC"));
scalar EPO = readScalar(engineSetup.lookup("EPO"));

dictionary simulControls(engineSetup.subDict("simulationControls"));

scalar startTime = readScalar(simulControls.lookup("startTime"));
scalar endTime = readScalar(simulControls.lookup("endTime"));

scalarField IPCTimes(0);
scalarField EPOTimes(0);
scalarField SATimes(0);

scalar curIPC = IPC;

labelList rotorCellsAddressing(0);

label curRotorIndex = 0;

labelList whichRotor(0);
labelList whichRotorEPO(0);
labelList whichRotorSA(0);

label globalIPC = 0;

for(label nc = 0; nc < nCycles+1; nc++)
{
    scalar curIPC = IPC;

    for(label nr = 0; nr < 3; nr++)
    {
        IPCTimes.append(curIPC + 1080*nc);

        globalIPC++;

        curIPC -= 360;

        if(curRotorIndex == 2)
        {
            whichRotor.append(curRotorIndex);
            curRotorIndex = 0;
        }
        else
        {
            whichRotor.append(curRotorIndex);
            curRotorIndex += 1;
        }
    }
}

Info << "IPCTimes = " << IPCTimes << endl;

curRotorIndex = 0;
label globalEPO = 0;

for(label nc = 0; nc < nCycles+1; nc++)
{
    scalar curEPO = EPO;

    for(label nr = 0; nr < 3; nr++)
    {
        EPOTimes.append(curEPO + 1080*nc);

        globalEPO++;

        curEPO -= 360;

        if(curRotorIndex == 2)
        {
            whichRotorEPO.append(curRotorIndex);
            curRotorIndex = 0;
        }
        else
        {
            whichRotorEPO.append(curRotorIndex);
            curRotorIndex += 1;
        }

    }
}


Info << "EPOTimes  = " << EPOTimes << endl;

SortableList<scalar> simulationTimes(0);

boolList isEPO(0);
boolList isIPC(0);
simulationTimes.append(startTime);
simulationTimes.append(endTime);

labelList rotorOrder(0);

forAll(IPCTimes, timei)
{
    if(IPCTimes[timei] > startTime)
    {
        label curSize = simulationTimes.size();
        if
        (
            (simulationTimes[curSize]-1) != IPCTimes[timei]
            &&
            IPCTimes[timei] != endTime
        )
        {
            simulationTimes.append(IPCTimes[timei]);
            //rotorOrder.append(rotorCellsAddressing[timei]);
        }
    }
}

forAll(EPOTimes, timei)
{
    if(EPOTimes[timei] > startTime)
    {
        label curSize = simulationTimes.size();
        if
        (
            (simulationTimes[curSize]-1) != EPOTimes[timei]
            &&
            EPOTimes[timei] != endTime
        )
        {
            simulationTimes.append(EPOTimes[timei]);
        }
    }
}

simulationTimes.sort();

label simulationSize = 0;

forAll(simulationTimes, timei)
{
    if(simulationTimes[timei] <= endTime)
    {
        simulationSize++;
    }
}

simulationTimes.setSize(simulationSize);


Info << "simulationTimes = " << simulationTimes << endl;
Info << "rotor order = " << rotorOrder << endl;

forAll(IPCTimes, timei)
{
    if(IPCTimes[timei] > startTime)
    {
        Info << "IPC = " << IPCTimes[timei] << ", rot = " << whichRotor[timei] << endl;
    }
}

dictionary createCase(engineSetup.subDict("createCase"));

word fullGeometryCaseName(createCase.lookup("fullGeometryCaseName"));
wordList singleChamberCaseNames(createCase.lookup("singleChamberCaseNames"));

dictionary initialConditions(engineSetup.subDict("initialConditions"));
wordList rotorCellZoneNames(initialConditions.lookup("rotorCellZoneNames"));

dictionary fullRotorDict(simulControls.subDict("fullGeometry"));
scalar deltaTFullRotor(readScalar(fullRotorDict.lookup("deltaT")));
scalar writeIntervalFullRotor(readScalar(fullRotorDict.lookup("writeInterval")));

dictionary singleChamberDict(simulControls.subDict("singleChamber"));
scalar deltaTChamber(readScalar(singleChamberDict.lookup("deltaT")));
scalar writeIntervalChamber(readScalar(singleChamberDict.lookup("writeInterval")));

word coldFlowSolver(simulControls.lookup("coldFlowSolver"));
word combustionSolver(simulControls.lookup("combustionSolver"));
Switch initializeChamberComposition(simulControls.lookup("initializeChamberComposition"));
word compositionInitializer(simulControls.lookup("compositionInitializer"));
label nCoresFullRotor(readLabel(simulControls.lookup("nCoresFullRotor")));
label nCoresSingleChamber(readLabel(simulControls.lookup("nCoresSingleChamber")));
word fieldMapper(simulControls.lookup("fieldMapper"));

wordList resetZDicts(simulControls.lookup("resetZDicts"));

scalarField resetEPCTimes(simulControls.lookup("resetEPCTimes"));
wordList resetEPCDicts(simulControls.lookup("resetEPCDicts"));

Switch restartOnCombustion(simulControls.lookup("restartOnCombustion"));

Switch setCombustionControls(simulControls.lookup("setCombustionControls"));

label nSparks = 0;
label sparkAdvance = 0;

if(setCombustionControls)
{

    dictionary combustionControls(simulControls.subDict("combustionControls"));
    nSparks = readLabel(combustionControls.lookup("nSparks"));
    sparkAdvance = readScalar(combustionControls.lookup("sparkAdvance"));

    curRotorIndex = 0;
    label globalSA = 0;

    for(label nc = 0; nc < nCycles+1; nc++)
    {
        scalar curSA = sparkAdvance;

        for(label nr = 0; nr < 3; nr++)
        {
            scalar thetaOffset = 0;
            
            if(nr == 2)
            {
                thetaOffset = 1080;
            }
            
            scalar thetaSA = curSA + 1080*nc + thetaOffset;
            
            curSA -= 360;

            if(thetaSA > startTime)
            {
                SATimes.append(thetaSA);
                
                globalSA++;


                if(curRotorIndex == 2)
                {
                    whichRotorSA.append(curRotorIndex);
                    curRotorIndex = 0;
                }
                else
                {
                    whichRotorSA.append(curRotorIndex);
                    curRotorIndex += 1;
                }
            }

        }
    }

    Info << "SATimes  = " << SATimes << endl;
    
}


wordList additionalTargetSets(0);

if(simulControls.found("additionalTargetSets"))
{
    additionalTargetSets = wordList(simulControls.lookup("additionalTargetSets"));
}

