dictionary caseSMG(engineSetup.subDict("caseSetupAndMeshGeneration"));

scalar startTime(readScalar(caseSMG.lookup("startTime")));
label nCycles (readLabel(caseSMG.lookup("nCycles")));
scalar endTime = startTime + nCycles*1080;

scalar IPC(readScalar(engineSetup.lookup("IPC")));
scalar EPO(readScalar(engineSetup.lookup("EPO")));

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


scalar y0Stator(readScalar(caseSMG.lookup("y0Stator")));
scalar apexAngle(readScalar(caseSMG.lookup("apexAngle")));
scalar thetaResolution(readScalar(caseSMG.lookup("thetaResolution")));
scalar thetaIntakeDeg(readScalar(caseSMG.lookup("thetaIntakeDeg")));
scalar thetaExhaustDeg(readScalar(caseSMG.lookup("thetaExhaustDeg")));
scalar dIntake(readScalar(caseSMG.lookup("dIntake")));
scalar dExhaust(readScalar(caseSMG.lookup("dExhaust")));
scalar lIntake(readScalar(caseSMG.lookup("lIntake")));
scalar lExhaust(readScalar(caseSMG.lookup("lExhaust")));
scalar intakeOffset(readScalar(caseSMG.lookup("intakeOffset")));
scalar exhaustOffset(readScalar(caseSMG.lookup("exhaustOffset")));
scalar sqRatioIntake(readScalar(caseSMG.lookup("sqRatioIntake")));
scalar sqRatioExhaust(readScalar(caseSMG.lookup("sqRatioExhaust")));
scalar sqRatioSparks(readScalar(caseSMG.lookup("sqRatioSparks")));
scalar lExtrudeIntake(readScalar(caseSMG.lookup("lExtrudeIntake")));
scalar lExtrudeExhaust(readScalar(caseSMG.lookup("lExtrudeExhaust")));
scalar deltaTForMeshMotion(readScalar(caseSMG.lookup("deltaTForMeshMotion")));

label Nx(readLabel(caseSMG.lookup("Nx")));
label Ny(readLabel(caseSMG.lookup("Ny")));
label Nz(readLabel(caseSMG.lookup("Nz")));
label pLineResolution(readLabel(caseSMG.lookup("pLineResolution")));
label nxyIntake(readLabel(caseSMG.lookup("nxyIntake")));
label nxyExhaust(readLabel(caseSMG.lookup("nxyExhaust")));
label nzIntake(readLabel(caseSMG.lookup("nzIntake")));
label nzExhaust(readLabel(caseSMG.lookup("nzExhaust")));
label nSparks(readLabel(caseSMG.lookup("nSparks")));
label nxySparks(readLabel(caseSMG.lookup("nxySparks")));
label nzSparks(readLabel(caseSMG.lookup("nzSparks")));
label nLayersExtrudeIntake(readLabel(caseSMG.lookup("nLayersExtrudeIntake")));
label nLayersExtrudeExhaust(readLabel(caseSMG.lookup("nLayersExtrudeExhaust")));

scalarField dSparks(caseSMG.lookup("dSparks"));
scalarField hSparks(caseSMG.lookup("hSparks"));
scalarField thetaSparksDeg(caseSMG.lookup("thetaSparksDeg"));
scalarField ySparks(caseSMG.lookup("ySparks"));

Switch mergeMesh(caseSMG.lookup("mergeMesh"));
Switch includeRotorGeometry(caseSMG.lookup("includeRotorGeometry"));
Switch snapHead(caseSMG.lookup("snapHead"));

Switch useAlternativeCreateBaffles(caseSMG.lookup("useAlternativeCreateBaffles"));

Switch checkMeshDuringMotion(caseSMG.lookup("checkMeshDuringMotion"));


Switch extrudeIntake(caseSMG.lookup("extrudeIntake"));
Switch extrudeExhaust(caseSMG.lookup("extrudeExhaust"));

word caseToMerge(caseSMG.lookup("caseToMerge"));
word rotorGeometryFile(caseSMG.lookup("rotorGeometryFile"));
word ofSnappyVersion(caseSMG.lookup("ofSnappyVersion"));

fileName rotorGeometryPath(caseSMG.lookup("rotorGeometryPath"));

word backgroundMeshType("separatedIntakeExhaust");

if(caseSMG.found("backgroundMeshType"))
{
    backgroundMeshType = word(caseSMG.lookup("backgroundMeshType"));
}


scalar yMin(backgroundMeshType=="separatedIntakeExhaust"?0.0:readScalar(caseSMG.lookup("yMin")));
scalar yMax(backgroundMeshType=="separatedIntakeExhaust"?0.0:readScalar(caseSMG.lookup("yMax")));
scalar zMax(backgroundMeshType=="separatedIntakeExhaust"?0.0:readScalar(caseSMG.lookup("zMax")));
label nxSingleBlock(backgroundMeshType=="separatedIntakeExhaust"?0.0:readLabel(caseSMG.lookup("nxSingleBlock")));
label nySingleBlock(backgroundMeshType=="separatedIntakeExhaust"?0.0:readLabel(caseSMG.lookup("nySingleBlock")));
label nzSingleBlock(backgroundMeshType=="separatedIntakeExhaust"?0.0:readLabel(caseSMG.lookup("nzSingleBlock")));
label nxExtrudedExhaust(backgroundMeshType=="separatedIntakeExhaust"?0.0:readLabel(caseSMG.lookup("nxExtrudedExhaust")));
label nxExtrudedIntake(backgroundMeshType=="separatedIntakeExhaust"?0.0:readLabel(caseSMG.lookup("nxExtrudedIntake")));
scalar deltaXExtrudedIntake(backgroundMeshType=="separatedIntakeExhaust"?0.0:readScalar(caseSMG.lookup("deltaXExtrudedIntake")));
scalar deltaXExtrudedExhaust(backgroundMeshType=="separatedIntakeExhaust"?0.0:readScalar(caseSMG.lookup("deltaXExtrudedExhaust")));

wordList topoSetDicts(caseSMG.lookup("topoSetDicts"));

Switch mergeProtrusion(caseSMG.lookup("mergeProtrusion"));
Switch includeProtrusions(caseSMG.lookup("includeProtrusions"));


word caseProtrusion(caseSMG.lookup("caseProtrusion"));
Switch snapProtrusion(caseSMG.lookup("snapProtrusion"));

scalar yMinSpark = (readScalar(caseSMG.lookup("yMinSpark")));
scalar yMaxSpark = (readScalar(caseSMG.lookup("yMaxSpark")));
scalar zMinSpark = (readScalar(caseSMG.lookup("zMinSpark")));

scalar nxSparkBlock = (readLabel(caseSMG.lookup("nxSparkSingleBlock")));
scalar nySparkBlock = (readLabel(caseSMG.lookup("nySparkSingleBlock")));
scalar nzSparkBlock = (readLabel(caseSMG.lookup("nzSparkSingleBlock")));

scalar thetaInitSparkDeg = readScalar(caseSMG.lookup("thetaInitSparkDeg"));
scalar thetaEndSparkDeg = readScalar(caseSMG.lookup("thetaEndSparkDeg"));
 

if(!setOnlySingleChambers)
{

    if(!test)
    {

        fileName caseNamePath = fullGeometryCaseName;

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        //dictionary meshParametersDict(engineGeometry.subDict("meshParameters"));
        //engineGeometry.remove(meshParametersDict);

        engineGeometry.subDict("meshParameters").remove("startTime");
        engineGeometry.subDict("meshParameters").add("startTime",startTime);

        engineGeometry.subDict("meshParameters").remove("endTime");
        engineGeometry.subDict("meshParameters").add("endTime",startTime+nCycles*1080);

        engineGeometry.subDict("meshParameters").remove("y0Stator");
        engineGeometry.subDict("meshParameters").add("y0Stator",y0Stator);
        engineGeometry.subDict("meshParameters").remove("apexAngle");
        engineGeometry.subDict("meshParameters").add("apexAngle",apexAngle);
        engineGeometry.subDict("meshParameters").remove("Nx");
        engineGeometry.subDict("meshParameters").add("Nx",Nx);
        engineGeometry.subDict("meshParameters").remove("Ny");
        engineGeometry.subDict("meshParameters").add("Ny",Ny);
        engineGeometry.subDict("meshParameters").remove("Nz");
        engineGeometry.subDict("meshParameters").add("Nz",Nz);
        engineGeometry.subDict("meshParameters").remove("thetaResolution");
        engineGeometry.subDict("meshParameters").add("thetaResolution",thetaResolution);
        engineGeometry.subDict("meshParameters").remove("pLineResolution");
        engineGeometry.subDict("meshParameters").add("pLineResolution",pLineResolution);
        engineGeometry.subDict("meshParameters").remove("thetaIntakeDeg");
        engineGeometry.subDict("meshParameters").add("thetaIntakeDeg",thetaIntakeDeg);
        engineGeometry.subDict("meshParameters").remove("thetaExhaustDeg");
        engineGeometry.subDict("meshParameters").add("thetaExhaustDeg",thetaExhaustDeg);
        engineGeometry.subDict("meshParameters").remove("dIntake");
        engineGeometry.subDict("meshParameters").add("dIntake",dIntake);
        engineGeometry.subDict("meshParameters").remove("dExhaust");
        engineGeometry.subDict("meshParameters").add("dExhaust",dExhaust);
        engineGeometry.subDict("meshParameters").remove("lIntake");
        engineGeometry.subDict("meshParameters").add("lIntake",lIntake);
        engineGeometry.subDict("meshParameters").remove("lExhaust");
        engineGeometry.subDict("meshParameters").add("lExhaust",lExhaust);
        engineGeometry.subDict("meshParameters").remove("nxyIntake");
        engineGeometry.subDict("meshParameters").add("nxyIntake",nxyIntake);
        engineGeometry.subDict("meshParameters").remove("nxyExhaust");
        engineGeometry.subDict("meshParameters").add("nxyExhaust",nxyExhaust);
        engineGeometry.subDict("meshParameters").remove("nzIntake");
        engineGeometry.subDict("meshParameters").add("nzIntake",nzIntake);
        engineGeometry.subDict("meshParameters").remove("nzExhaust");
        engineGeometry.subDict("meshParameters").add("nzExhaust",nzExhaust);
        engineGeometry.subDict("meshParameters").remove("intakeOffset");
        engineGeometry.subDict("meshParameters").add("intakeOffset",intakeOffset);
        engineGeometry.subDict("meshParameters").remove("exhaustOffset");
        engineGeometry.subDict("meshParameters").add("exhaustOffset",exhaustOffset);
        engineGeometry.subDict("meshParameters").remove("sqRatioIntake");
        engineGeometry.subDict("meshParameters").add("sqRatioIntake",sqRatioIntake);
        engineGeometry.subDict("meshParameters").remove("sqRatioExhaust");
        engineGeometry.subDict("meshParameters").add("sqRatioExhaust",sqRatioExhaust);
        engineGeometry.subDict("meshParameters").remove("nSparks");
        engineGeometry.subDict("meshParameters").add("nSparks",nSparks);
        engineGeometry.subDict("meshParameters").remove("dSparks");
        engineGeometry.subDict("meshParameters").add("dSparks",dSparks);
        engineGeometry.subDict("meshParameters").remove("hSparks");
        engineGeometry.subDict("meshParameters").add("hSparks",hSparks);
        engineGeometry.subDict("meshParameters").remove("thetaSparksDeg");
        engineGeometry.subDict("meshParameters").add("thetaSparksDeg",thetaSparksDeg);
        engineGeometry.subDict("meshParameters").remove("ySparks");
        engineGeometry.subDict("meshParameters").add("ySparks",ySparks);
        engineGeometry.subDict("meshParameters").remove("sqRatioSparks");
        engineGeometry.subDict("meshParameters").add("sqRatioSparks",sqRatioSparks);
        engineGeometry.subDict("meshParameters").remove("nxySparks");
        engineGeometry.subDict("meshParameters").add("nxySparks",nxySparks);
        engineGeometry.subDict("meshParameters").remove("nzSparks");
        engineGeometry.subDict("meshParameters").add("nzSparks",nzSparks);
        engineGeometry.subDict("meshParameters").remove("mergeMesh");
        engineGeometry.subDict("meshParameters").add("mergeMesh",mergeMesh);
        engineGeometry.subDict("meshParameters").remove("caseToMerge");
        engineGeometry.subDict("meshParameters").add("caseToMerge",caseToMerge);
        engineGeometry.subDict("meshParameters").remove("includeRotorGeometry");
        engineGeometry.subDict("meshParameters").add("includeRotorGeometry",includeRotorGeometry);
        engineGeometry.subDict("meshParameters").remove("rotorGeometryPath");
        engineGeometry.subDict("meshParameters").add("rotorGeometryPath",rotorGeometryPath);
        engineGeometry.subDict("meshParameters").remove("rotorGeometryFile");
        engineGeometry.subDict("meshParameters").add("rotorGeometryFile",rotorGeometryFile);
        engineGeometry.subDict("meshParameters").remove("snapHead");
        engineGeometry.subDict("meshParameters").add("snapHead",snapHead);
        engineGeometry.subDict("meshParameters").remove("ofSnappyVersion");
        engineGeometry.subDict("meshParameters").add("ofSnappyVersion",ofSnappyVersion);
        engineGeometry.subDict("meshParameters").remove("extrudeIntake");
        engineGeometry.subDict("meshParameters").add("extrudeIntake",extrudeIntake);
        engineGeometry.subDict("meshParameters").remove("nLayersExtrudeIntake");
        engineGeometry.subDict("meshParameters").add("nLayersExtrudeIntake",nLayersExtrudeIntake);
        engineGeometry.subDict("meshParameters").remove("lExtrudeIntake");
        engineGeometry.subDict("meshParameters").add("lExtrudeIntake",lExtrudeIntake);
        engineGeometry.subDict("meshParameters").remove("extrudeExhaust");
        engineGeometry.subDict("meshParameters").add("extrudeExhaust",extrudeExhaust);
        engineGeometry.subDict("meshParameters").remove("nLayersExtrudeExhaust");
        engineGeometry.subDict("meshParameters").add("nLayersExtrudeExhaust",nLayersExtrudeExhaust);
        engineGeometry.subDict("meshParameters").remove("lExtrudeExhaust");
        engineGeometry.subDict("meshParameters").add("lExtrudeExhaust",lExtrudeExhaust);

        engineGeometry.subDict("meshParameters").remove("useAlternativeCreateBaffles");
        engineGeometry.subDict("meshParameters").add("useAlternativeCreateBaffles",useAlternativeCreateBaffles);

        engineGeometry.subDict("meshParameters").remove("backgroundMeshType");
        engineGeometry.subDict("meshParameters").add("backgroundMeshType",backgroundMeshType);
        
        if(backgroundMeshType != "separatedIntakeExhaust")
        {
        
            engineGeometry.subDict("meshParameters").remove("yMin");
            engineGeometry.subDict("meshParameters").add("yMin",yMin);
            engineGeometry.subDict("meshParameters").remove("yMax");
            engineGeometry.subDict("meshParameters").add("yMax",yMax);
            engineGeometry.subDict("meshParameters").remove("zMax");
            engineGeometry.subDict("meshParameters").add("zMax",zMax);
            engineGeometry.subDict("meshParameters").remove("nxSingleBlock");
            engineGeometry.subDict("meshParameters").add("nxSingleBlock",nxSingleBlock);
            engineGeometry.subDict("meshParameters").remove("nySingleBlock");
            engineGeometry.subDict("meshParameters").add("nySingleBlock",nySingleBlock);
            engineGeometry.subDict("meshParameters").remove("nzSingleBlock");
            engineGeometry.subDict("meshParameters").add("nzSingleBlock",nzSingleBlock);
            engineGeometry.subDict("meshParameters").remove("nxExtrudedExhaust");
            engineGeometry.subDict("meshParameters").add("nxExtrudedExhaust",nxExtrudedExhaust);
            engineGeometry.subDict("meshParameters").remove("nxExtrudedIntake");
            engineGeometry.subDict("meshParameters").add("nxExtrudedIntake",nxExtrudedIntake);
            engineGeometry.subDict("meshParameters").remove("deltaXExtrudedIntake");
            engineGeometry.subDict("meshParameters").add("deltaXExtrudedIntake",deltaXExtrudedIntake);
            engineGeometry.subDict("meshParameters").remove("deltaXExtrudedExhaust");
            engineGeometry.subDict("meshParameters").add("deltaXExtrudedExhaust",deltaXExtrudedExhaust);

        }

        engineGeometry.subDict("meshParameters").remove("topoSetDicts");
        engineGeometry.subDict("meshParameters").add("topoSetDicts",topoSetDicts);

                    
        //engineGeometry.add(meshParametersDict);
	    engineGeometry.remove("checkMesh");
	    engineGeometry.add("checkMesh", checkMeshDuringMotion);

        if(includeProtrusions)
        {
                       
            engineGeometry.subDict("meshParameters").remove("mergeProtrusion");
            engineGeometry.subDict("meshParameters").add("mergeProtrusion",mergeProtrusion);

            engineGeometry.subDict("meshParameters").remove("includeProtrusions");
            engineGeometry.subDict("meshParameters").add("includeProtrusions",includeProtrusions);
            
            engineGeometry.subDict("meshParameters").remove("caseProtrusion");
            engineGeometry.subDict("meshParameters").add("caseProtrusion",caseProtrusion);

            engineGeometry.subDict("meshParameters").remove("snapProtrusion");
            engineGeometry.subDict("meshParameters").add("snapProtrusion",snapProtrusion);

            engineGeometry.subDict("meshParameters").remove("yMinSpark");
            engineGeometry.subDict("meshParameters").add("yMinSpark",yMinSpark);

            engineGeometry.subDict("meshParameters").remove("yMaxSpark");
            engineGeometry.subDict("meshParameters").add("yMaxSpark",yMaxSpark);

            engineGeometry.subDict("meshParameters").remove("zMinSpark");
            engineGeometry.subDict("meshParameters").add("zMinSpark",zMinSpark);

            engineGeometry.subDict("meshParameters").remove("nxSparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nxSparkSingleBlock",nxSparkBlock);

            engineGeometry.subDict("meshParameters").remove("nySparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nySparkSingleBlock",nySparkBlock);

            engineGeometry.subDict("meshParameters").remove("nzSparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nzSparkSingleBlock",nzSparkBlock);

            engineGeometry.subDict("meshParameters").remove("thetaInitSparkDeg");
            engineGeometry.subDict("meshParameters").add("thetaInitSparkDeg",thetaInitSparkDeg);

            engineGeometry.subDict("meshParameters").remove("thetaEndSparkDeg");
            engineGeometry.subDict("meshParameters").add("thetaEndSparkDeg",thetaEndSparkDeg);

        }


        engineGeometry.regIOobject::write();
        

    }

}

scalarField chamberStartTimes(3);

for(label i = 0; i < 3; i++)
{
    bool foundStart = false;
    scalar IPCStart = 0;
    Info << "chamber is " << i << endl;
    
    forAll(IPCTimes, timei)
    {
        label curRotorIndex = whichRotor[timei];
        //Info << "curRotorIndex = " << curRotorIndex << ", nRotor = " << i << ", IPC = " <<  IPCTimes[timei] << endl;
        if
        (
            (curRotorIndex == i)
            && 
            (IPCTimes[timei] > startTime)
            &&
            !foundStart
        )
        {
            foundStart = true;
            IPCStart = IPCTimes[timei];
            Info << "Found IPC at " << IPCStart << ", rotor = " << i << endl;
            chamberStartTimes[i] = IPCStart;
        }
    }
}


if(!test)
{
    for(label i = 0; i < 3; i++)
    {

        const fileName rotorCaseNamePath = singleChamberCaseNames[i];

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            rotorCaseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        
        
        engineGeometry.subDict("meshParameters").remove("startTime");
        //engineGeometry.subDict("meshParameters").add("startTime",startTime);
        engineGeometry.subDict("meshParameters").add("startTime",chamberStartTimes[i]);

        engineGeometry.subDict("meshParameters").remove("endTime");
        engineGeometry.subDict("meshParameters").add("endTime",chamberStartTimes[i]+nCycles*1080);

        engineGeometry.subDict("meshParameters").remove("y0Stator");
        engineGeometry.subDict("meshParameters").add("y0Stator",y0Stator);
        engineGeometry.subDict("meshParameters").remove("apexAngle");
        engineGeometry.subDict("meshParameters").add("apexAngle",apexAngle);
        engineGeometry.subDict("meshParameters").remove("Nx");
        engineGeometry.subDict("meshParameters").add("Nx",Nx);
        engineGeometry.subDict("meshParameters").remove("Ny");
        engineGeometry.subDict("meshParameters").add("Ny",Ny);
        engineGeometry.subDict("meshParameters").remove("Nz");
        engineGeometry.subDict("meshParameters").add("Nz",Nz);
        engineGeometry.subDict("meshParameters").remove("thetaResolution");
        engineGeometry.subDict("meshParameters").add("thetaResolution",thetaResolution);
        engineGeometry.subDict("meshParameters").remove("pLineResolution");
        engineGeometry.subDict("meshParameters").add("pLineResolution",pLineResolution);
        engineGeometry.subDict("meshParameters").remove("thetaIntakeDeg");
        engineGeometry.subDict("meshParameters").add("thetaIntakeDeg",thetaIntakeDeg);
        engineGeometry.subDict("meshParameters").remove("thetaExhaustDeg");
        engineGeometry.subDict("meshParameters").add("thetaExhaustDeg",thetaExhaustDeg);
        engineGeometry.subDict("meshParameters").remove("dIntake");
        engineGeometry.subDict("meshParameters").add("dIntake",dIntake);
        engineGeometry.subDict("meshParameters").remove("dExhaust");
        engineGeometry.subDict("meshParameters").add("dExhaust",dExhaust);
        engineGeometry.subDict("meshParameters").remove("lIntake");
        engineGeometry.subDict("meshParameters").add("lIntake",lIntake);
        engineGeometry.subDict("meshParameters").remove("lExhaust");
        engineGeometry.subDict("meshParameters").add("lExhaust",lExhaust);
        engineGeometry.subDict("meshParameters").remove("nxyIntake");
        engineGeometry.subDict("meshParameters").add("nxyIntake",nxyIntake);
        engineGeometry.subDict("meshParameters").remove("nxyExhaust");
        engineGeometry.subDict("meshParameters").add("nxyExhaust",nxyExhaust);
        engineGeometry.subDict("meshParameters").remove("nzIntake");
        engineGeometry.subDict("meshParameters").add("nzIntake",nzIntake);
        engineGeometry.subDict("meshParameters").remove("nzExhaust");
        engineGeometry.subDict("meshParameters").add("nzExhaust",nzExhaust);
        engineGeometry.subDict("meshParameters").remove("intakeOffset");
        engineGeometry.subDict("meshParameters").add("intakeOffset",intakeOffset);
        engineGeometry.subDict("meshParameters").remove("exhaustOffset");
        engineGeometry.subDict("meshParameters").add("exhaustOffset",exhaustOffset);
        engineGeometry.subDict("meshParameters").remove("sqRatioIntake");
        engineGeometry.subDict("meshParameters").add("sqRatioIntake",sqRatioIntake);
        engineGeometry.subDict("meshParameters").remove("sqRatioExhaust");
        engineGeometry.subDict("meshParameters").add("sqRatioExhaust",sqRatioExhaust);
        engineGeometry.subDict("meshParameters").remove("nSparks");
        engineGeometry.subDict("meshParameters").add("nSparks",nSparks);
        engineGeometry.subDict("meshParameters").remove("dSparks");
        engineGeometry.subDict("meshParameters").add("dSparks",dSparks);
        engineGeometry.subDict("meshParameters").remove("hSparks");
        engineGeometry.subDict("meshParameters").add("hSparks",hSparks);
        engineGeometry.subDict("meshParameters").remove("thetaSparksDeg");
        engineGeometry.subDict("meshParameters").add("thetaSparksDeg",thetaSparksDeg);
        engineGeometry.subDict("meshParameters").remove("ySparks");
        engineGeometry.subDict("meshParameters").add("ySparks",ySparks);
        engineGeometry.subDict("meshParameters").remove("sqRatioSparks");
        engineGeometry.subDict("meshParameters").add("sqRatioSparks",sqRatioSparks);
        engineGeometry.subDict("meshParameters").remove("nxySparks");
        engineGeometry.subDict("meshParameters").add("nxySparks",nxySparks);
        engineGeometry.subDict("meshParameters").remove("nzSparks");
        engineGeometry.subDict("meshParameters").add("nzSparks",nzSparks);
        engineGeometry.subDict("meshParameters").remove("mergeMesh");
        engineGeometry.subDict("meshParameters").add("mergeMesh",false);
        engineGeometry.subDict("meshParameters").remove("caseToMerge");
        engineGeometry.subDict("meshParameters").add("caseToMerge",caseToMerge);
        engineGeometry.subDict("meshParameters").remove("includeRotorGeometry");
        engineGeometry.subDict("meshParameters").add("includeRotorGeometry",includeRotorGeometry);
        engineGeometry.subDict("meshParameters").remove("rotorGeometryPath");
        engineGeometry.subDict("meshParameters").add("rotorGeometryPath",rotorGeometryPath);
        engineGeometry.subDict("meshParameters").remove("rotorGeometryFile");
        engineGeometry.subDict("meshParameters").add("rotorGeometryFile",rotorGeometryFile);
        engineGeometry.subDict("meshParameters").remove("snapHead");
        engineGeometry.subDict("meshParameters").add("snapHead",false);
        engineGeometry.subDict("meshParameters").remove("ofSnappyVersion");
        engineGeometry.subDict("meshParameters").add("ofSnappyVersion",ofSnappyVersion);
        engineGeometry.subDict("meshParameters").remove("extrudeIntake");
        engineGeometry.subDict("meshParameters").add("extrudeIntake",false);
        engineGeometry.subDict("meshParameters").remove("nLayersExtrudeIntake");
        engineGeometry.subDict("meshParameters").add("nLayersExtrudeIntake",nLayersExtrudeIntake);
        engineGeometry.subDict("meshParameters").remove("lExtrudeIntake");
        engineGeometry.subDict("meshParameters").add("lExtrudeIntake",lExtrudeIntake);
        engineGeometry.subDict("meshParameters").remove("extrudeExhaust");
        engineGeometry.subDict("meshParameters").add("extrudeExhaust",false);
        engineGeometry.subDict("meshParameters").remove("nLayersExtrudeExhaust");
        engineGeometry.subDict("meshParameters").add("nLayersExtrudeExhaust",nLayersExtrudeExhaust);
        engineGeometry.subDict("meshParameters").remove("lExtrudeExhaust");
        engineGeometry.subDict("meshParameters").add("lExtrudeExhaust",lExtrudeExhaust);

        if(backgroundMeshType != "separatedIntakeExhaust")
        {
        
            engineGeometry.subDict("meshParameters").remove("yMin");
            engineGeometry.subDict("meshParameters").add("yMin",yMin);
            engineGeometry.subDict("meshParameters").remove("yMax");
            engineGeometry.subDict("meshParameters").add("yMax",yMax);
            engineGeometry.subDict("meshParameters").remove("zMax");
            engineGeometry.subDict("meshParameters").add("zMax",zMax);
            engineGeometry.subDict("meshParameters").remove("nxSingleBlock");
            engineGeometry.subDict("meshParameters").add("nxSingleBlock",nxSingleBlock);
            engineGeometry.subDict("meshParameters").remove("nySingleBlock");
            engineGeometry.subDict("meshParameters").add("nySingleBlock",nySingleBlock);
            engineGeometry.subDict("meshParameters").remove("nzSingleBlock");
            engineGeometry.subDict("meshParameters").add("nzSingleBlock",nzSingleBlock);
            engineGeometry.subDict("meshParameters").remove("nxExtrudedExhaust");
            engineGeometry.subDict("meshParameters").add("nxExtrudedExhaust",nxExtrudedExhaust);
            engineGeometry.subDict("meshParameters").remove("nxExtrudedIntake");
            engineGeometry.subDict("meshParameters").add("nxExtrudedIntake",nxExtrudedIntake);
            engineGeometry.subDict("meshParameters").remove("deltaXExtrudedIntake");
            engineGeometry.subDict("meshParameters").add("deltaXExtrudedIntake",deltaXExtrudedIntake);
            engineGeometry.subDict("meshParameters").remove("deltaXExtrudedExhaust");
            engineGeometry.subDict("meshParameters").add("deltaXExtrudedExhaust",deltaXExtrudedExhaust);

        }

        if(includeProtrusions)
        {
 
            engineGeometry.subDict("meshParameters").remove("mergeProtrusion");
            engineGeometry.subDict("meshParameters").add("mergeProtrusion",mergeProtrusion);

            engineGeometry.subDict("meshParameters").remove("includeProtrusions");
            engineGeometry.subDict("meshParameters").add("includeProtrusions",includeProtrusions);
            
            engineGeometry.subDict("meshParameters").remove("caseProtrusion");
            engineGeometry.subDict("meshParameters").add("caseProtrusion",caseProtrusion);

            engineGeometry.subDict("meshParameters").remove("snapProtrusion");
            engineGeometry.subDict("meshParameters").add("snapProtrusion",snapProtrusion);

            engineGeometry.subDict("meshParameters").remove("yMinSpark");
            engineGeometry.subDict("meshParameters").add("yMinSpark",yMinSpark);

            engineGeometry.subDict("meshParameters").remove("yMaxSpark");
            engineGeometry.subDict("meshParameters").add("yMaxSpark",yMaxSpark);

            engineGeometry.subDict("meshParameters").remove("zMinSpark");
            engineGeometry.subDict("meshParameters").add("zMinSpark",zMinSpark);

            engineGeometry.subDict("meshParameters").remove("nxSparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nxSparkSingleBlock",nxSparkBlock);

            engineGeometry.subDict("meshParameters").remove("nySparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nySparkSingleBlock",nySparkBlock);

            engineGeometry.subDict("meshParameters").remove("nzSparkSingleBlock");
            engineGeometry.subDict("meshParameters").add("nzSparkSingleBlock",nzSparkBlock);

            engineGeometry.subDict("meshParameters").remove("thetaInitSparkDeg");
            engineGeometry.subDict("meshParameters").add("thetaInitSparkDeg",thetaInitSparkDeg);

            engineGeometry.subDict("meshParameters").remove("thetaEndSparkDeg");
            engineGeometry.subDict("meshParameters").add("thetaEndSparkDeg",thetaEndSparkDeg);

        }


        engineGeometry.subDict("meshParameters").remove("topoSetDicts");
        engineGeometry.subDict("meshParameters").add("topoSetDicts",topoSetDicts);
        
        //engineGeometry.add(meshParametersDict);

		engineGeometry.remove("checkMesh");
		engineGeometry.add("checkMesh", checkMeshDuringMotion);

        engineGeometry.regIOobject::write();


    }
}

