if(setInitialConditions)
{

    dictionary initialConditions(engineSetup.subDict("initialConditions"));

    fileName initDataFileName = initialConditions.lookup("initDataFileName");

    wordList rotorCellZoneNames(initialConditions.lookup("rotorCellZoneNames"));
    word intakeCellZoneName(initialConditions.lookup("intakeCellZoneName"));
    word exhaustCellZoneName(initialConditions.lookup("exhaustCellZoneName"));

    scalar pRot1 = readScalar(initialConditions.lookup("p-"+rotorCellZoneNames[0]));
    scalar pRot2 = readScalar(initialConditions.lookup("p-"+rotorCellZoneNames[1]));
    scalar pRot3 = readScalar(initialConditions.lookup("p-"+rotorCellZoneNames[2]));

    scalar TRot1 = readScalar(initialConditions.lookup("T-"+rotorCellZoneNames[0]));
    scalar TRot2 = readScalar(initialConditions.lookup("T-"+rotorCellZoneNames[1]));
    scalar TRot3 = readScalar(initialConditions.lookup("T-"+rotorCellZoneNames[2]));

    word fuelName(initialConditions.lookup("fuelName"));

    dictionary EPCConditions(initialConditions.subDict("EPC"));

    scalar O2EPC(readScalar(EPCConditions.lookup("O2")));
    scalar CO2EPC(readScalar(EPCConditions.lookup("CO2")));
    scalar H2OEPC(readScalar(EPCConditions.lookup("H2O")));
    scalar COEPC(readScalar(EPCConditions.lookup("CO")));
    scalar H2EPC(readScalar(EPCConditions.lookup("H2")));

    scalar N2EPC = 1.0 - (O2EPC+CO2EPC+H2OEPC+COEPC+H2EPC);

    dictionary exhaustConditions(initialConditions.subDict("exhaust"));

    scalar Texhaust(readScalar(exhaustConditions.lookup("T")));
    scalar pExhaust(readScalar(exhaustConditions.lookup("p")));

    dictionary intakeConditions(initialConditions.subDict("intake"));

    scalar Tintake(readScalar(intakeConditions.lookup("T")));
    scalar pIntake(readScalar(intakeConditions.lookup("p")));
    //scalar zIntake(readScalar(intakeConditions.lookup("Z")));

    scalar O2intake(readScalar(intakeConditions.lookup("O2")));
    scalar CO2intake(readScalar(intakeConditions.lookup("CO2")));
    scalar H2Ointake(readScalar(intakeConditions.lookup("H2O")));
    scalar fuelIntake(readScalar(intakeConditions.lookup("fuel")));

    scalar N2intake = 1.0 - (O2intake+CO2intake+H2Ointake+fuelIntake);

    // reset initial conditions in both setFieldsDicts files

    string setTrot1 = "foamDictionary -entry Trot1 -set " + Foam::name(TRot1) + " " + initDataFileName;
    runCommand(setTrot1, test);

    string setTrot2 = "foamDictionary -entry Trot2 -set " + Foam::name(TRot2) + " " + initDataFileName;
    runCommand(setTrot2, test);

    string setTrot3 = "foamDictionary -entry Trot3 -set " + Foam::name(TRot3) + " " + initDataFileName;
    runCommand(setTrot3, test);

    string setProt1 = "foamDictionary -entry prot1 -set " + Foam::name(pRot1) + " " + initDataFileName;
    runCommand(setProt1, test);

    string setProt2 = "foamDictionary -entry prot2 -set " + Foam::name(pRot2) + " " + initDataFileName;
    runCommand(setProt2, test);

    string setProt3 = "foamDictionary -entry prot3 -set " + Foam::name(pRot3) + " " + initDataFileName;
    runCommand(setProt3, test);

    string setO2Exh = "foamDictionary -entry O2exh -set " + Foam::name(O2EPC) + " " + initDataFileName;
    runCommand(setO2Exh, test);

    string setCO2Exh = "foamDictionary -entry CO2exh -set " + Foam::name(CO2EPC) + " " + initDataFileName;
    runCommand(setCO2Exh, test);

    string setH2OExh = "foamDictionary -entry H2Oexh -set " + Foam::name(H2OEPC) + " " + initDataFileName;
    runCommand(setH2OExh, test);

    string setCOExh = "foamDictionary -entry COexh -set " + Foam::name(COEPC) + " " + initDataFileName;
    runCommand(setCOExh, test);

    string setH2Exh = "foamDictionary -entry H2exh -set " + Foam::name(H2EPC) + " " + initDataFileName;
    runCommand(setH2Exh, test);

    string setN2Exh = "foamDictionary -entry N2exh -set " + Foam::name(N2EPC) + " " + initDataFileName;
    runCommand(setN2Exh, test);

    string setZfuel = "foamDictionary -entry Zfuel -set " + Foam::name(fuelIntake) + " " + initDataFileName;
    runCommand(setZfuel, test);

    string setFuelIn = "foamDictionary -entry " + fuelName + "in" + " -set " + Foam::name(fuelIntake) + " " + initDataFileName;
    runCommand(setFuelIn, test);

    string setTexhaust= "foamDictionary -entry Texhaust -set " + Foam::name(Texhaust) + " " + initDataFileName;
    runCommand(setTexhaust, test);

    string setPexhaust= "foamDictionary -entry pexhaust -set " + Foam::name(pExhaust) + " " + initDataFileName;
    runCommand(setPexhaust, test);

    string setTintake= "foamDictionary -entry Tintake -set " + Foam::name(Tintake) + " " + initDataFileName;
    runCommand(setTintake, test);

    string setPintake = "foamDictionary -entry pintake -set " + Foam::name(pIntake) + " " + initDataFileName;
    runCommand(setPintake, test);

    string setO2In = "foamDictionary -entry O2in -set " + Foam::name(O2intake) + " " + initDataFileName;
    runCommand(setO2In, test);

    string setN2In = "foamDictionary -entry N2in -set " + Foam::name(N2intake) + " " + initDataFileName;
    runCommand(setN2In, test);

    string setCO2In = "foamDictionary -entry CO2in -set " + Foam::name(CO2intake) + " " + initDataFileName;
    runCommand(setN2In, test);

    string setH2OIn = "foamDictionary -entry H2Oin -set " + Foam::name(H2Ointake) + " " + initDataFileName;
    runCommand(setN2In, test);

    fileName EPOFieldsDir = initialConditions.lookup("EPOFieldsDir");

    string copyEPO = "cp " + EPOFieldsDir + "/* " + fullGeometryCaseName + "/" + Foam::name(EPO);
    runCommand(copyEPO, test);

    string setFieldsFull = "setFields -case " + fullGeometryCaseName + " > " + fullGeometryCaseName  + ".setFields.log";
    runCommand(setFieldsFull, test);

    fileName IPCFieldsDir = initialConditions.lookup("IPCFieldsDir");


    /*
    for(label i = 0; i < 3; i++)
    {
        string copyIPC = "cp " + IPCFieldsDir + "/* " + singleChamberCaseNames[i] + "/" + Foam::name(IPC);
        runCommand(copyIPC, test);
    }
    */

    scalarField IPCTimes(0);

    scalar curIPC = IPC;

    label curRotorIndex = 0;

    labelList whichRotor(0);

    label globalIPC = 0;

    for(label nc = 0; nc < nCycles+1; nc++)
    {
        scalar curIPC = IPC;

        for(label nr = 0; nr < 3; nr++)
        {
            IPCTimes.append(curIPC + 1080*nc);

            globalIPC++;

            curIPC -= 360;

            if(curRotorIndex == 0)
            {
                whichRotor.append(curRotorIndex);
                curRotorIndex = 2;
            }
            else
            {
                whichRotor.append(curRotorIndex);
                curRotorIndex -= 1;
            }
        }
    }

    forAll(IPCTimes, nipci)
    {
        if
        (
            IPCTimes[nipci] >= startTime
            &&
            IPCTimes[nipci] <= endTime
        )
        {
            label rotorIndex = whichRotor[nipci];
            string copyIPC = "cp " + IPCFieldsDir + "/* " + singleChamberCaseNames[rotorIndex] + "/" + Foam::name(IPCTimes[nipci]);
            runCommand(copyIPC, test);
        }
    }

}



