dictionary caseSMG(engineSetup.subDict("caseSetupAndMeshGeneration"));

scalar startTime(readScalar(caseSMG.lookup("startTime")));
label nCycles (readLabel(caseSMG.lookup("nCycles")));
scalar endTime = startTime + nCycles*1080;

scalar IPC(readScalar(engineSetup.lookup("IPC")));
scalar EPO(readScalar(engineSetup.lookup("EPO")));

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

    //engineGeometry.add(meshParametersDict);
	engineGeometry.remove("checkMesh");
	engineGeometry.add("checkMesh", checkMeshDuringMotion);

    engineGeometry.regIOobject::write();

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

        //engineGeometry.add(meshParametersDict);

		engineGeometry.remove("checkMesh");
		engineGeometry.add("checkMesh", checkMeshDuringMotion);

        engineGeometry.regIOobject::write();


    }
}

/*
for(label i = 0; i < 3; i++)
{

    const fileName rotorCaseNamePath = singleChamberCaseNames[i];

    Time caseRunTime
    (
        Time::controlDictName,
        args.path(),
        rotorCaseNamePath
    );

    IOdictionary blockMeshDict
    (
        IOobject
        (
            "blockMeshDict",
            caseRunTime.system(),
            caseRunTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    blockMeshDict.remove("cellZoneName");
    blockMeshDict.add("cellZoneName","rotorCells"+Foam::name(i+1));

    blockMeshDict.regIOobject::write();

}
*/

/*

    //startTime -252;
    //nCycles 3;

    //IPC 418;
    //EPO -252;

    //y0Stator        0;
    //apexAngle       2;
    //Nx              20;
    //Ny              30;
    //Nz              140;
    //thetaResolution 2;
    //startTime       -252;
    //endTime         2988;
    //pLineResolution 100;
    //thetaIntakeDeg  52;
    //thetaExhaustDeg 125;
    //dIntake         0.055;
    //dExhaust        0.049;
    //lIntake         0.1;
    //lExhaust        0.041;
    //nxyIntake       24;
    //nxyExhaust      12;
    //nzIntake        30;
    //nzExhaust       15;
    //intakeOffset    0;
    //exhaustOffset   0;
    //sqRatioIntake   0.9999;
    //sqRatioExhaust  0.99;
    //nSparks         0;
    //dSparks         ( 0.005 );
    //hSparks         ( 0.01 );
    //thetaSparksDeg  ( 250 );
    //ySparks         ( 0 );
    //sqRatioSparks   0.8;
    //nxySparks       5;
    //nzSparks        5;
    //mergeMesh       true;
    //caseToMerge     intakeExhaustPipesR6thr98;
    //includeRotorGeometry on;
    //rotorGeometryPath "$FOAM_CASE/../surfaceFiles";
    //rotorGeometryFile "rotorC.stl";
    //snapHead        true;
    //ofSnappyVersion v2012;
    //extrudeIntake   on;
    //nLayersExtrudeIntake 50;
    //lExtrudeIntake  0.5;
    //extrudeExhaust  on;
    //nLayersExtrudeExhaust 50;
    //lExtrudeExhaust 0.5;

*/
