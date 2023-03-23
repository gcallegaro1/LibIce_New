OFstream totHeatOut(path/"totHeat"+extension);
OFstream heatOut(path/"heat"+extension);

volScalarField wallHeatFlux
(
    IOobject
    (
        "wallHeatFlux",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimEnergy/dimTime/dimLength/dimLength, 0.0)
);

#ifdef _splitHeatTransfer
    wordList patchesForHeatTransfer(0);

    label nWallPatches = 0;

    forAll(mesh.boundary(), patchi)
    {
        if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
        {
            nWallPatches++;
            patchesForHeatTransfer.setSize(nWallPatches);
            patchesForHeatTransfer[nWallPatches-1] = mesh.boundary()[patchi].name();
        }
    }

    mkDir(path/"heatTransfer");

    List<OFstream*> splitHeatOut(nWallPatches);

    forAll(splitHeatOut, kk)
    {
        splitHeatOut[kk] = new OFstream(path/"heatTransfer"/"heat."+patchesForHeatTransfer[kk]+extension);
    }
#endif

#ifdef _localheatTransfer

    nWallPatches = 0;
    //wordList patchesForHeatTransfer(0);
    labelList patchIndexesForHeatTransfer(0);

    forAll(mesh.boundary(), patchi)
    {
        if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
        {
            nWallPatches++;
            //patchesForHeatTransfer.setSize(nWallPatches);
            patchIndexesForHeatTransfer.setSize(nWallPatches);
            //patchesForHeatTransfer[nWallPatches-1] = mesh.boundary()[patchi].name();
            patchIndexesForHeatTransfer[nWallPatches-1] = patchi;
        }
    }

    fileName htwPath = args.rootPath()+"/"+args.globalCaseName();

    mkDir(htwPath/"heatTransfer");

    List<OFstream*> avgHTFile(nWallPatches);

    forAll(avgHTFile, kk)
    {
        avgHTFile[kk] = new OFstream(htwPath/"heatTransfer"/patchesForHeatTransfer[kk]+extension);
    }

//    OFstream pointPatchHTW(path/"heatTransfer"/"pointPatchHTW.Cyl");

    scalarField cumHT(nWallPatches,0);

    Switch writeHeatTransferEveryTimeStep(true);
    scalar writeHeatTransferTimeInterval(0);

    if(runTime.controlDict().found("writeHeatTransferEveryTimeStep"))
    {

        Info << "found writeHeatTransferEveryTimeStep" << endl;

        writeHeatTransferEveryTimeStep = Switch(runTime.controlDict().lookup("writeHeatTransferEveryTimeStep"));
        writeHeatTransferTimeInterval = readScalar(runTime.controlDict().lookup("writeHeatTransferTimeInterval"));
    }

    scalarField timeStepValuesForHeatTransfer(0);
    scalar minTheta = -720;
    scalar maxTheta = 1440;
    label nIntervalsForHeatTransfer = 0;

    if(writeHeatTransferTimeInterval)
    {
        nIntervalsForHeatTransfer = (maxTheta - minTheta)/writeHeatTransferTimeInterval + 1;
    }

    for(label i = 0; i < nIntervalsForHeatTransfer; i++)
    {
        timeStepValuesForHeatTransfer.setSize(i+1);
        timeStepValuesForHeatTransfer[i] = -720 + scalar(i)*writeHeatTransferTimeInterval;
    }

    Switch writeHeatTransferFiles(true);
    if(runTime.controlDict().found("writeHeatTransferFiles"))
    {
        writeHeatTransferFiles = Switch(runTime.controlDict().lookup("writeHeatTransferFiles"));
    }
    
    if(writeHeatTransferFiles)
    {
        Info << "--> Write LOCAL heat transfer files!!  --> Used timestep for local heat transfer = " << timeStepValuesForHeatTransfer << endl;
    }

#endif
