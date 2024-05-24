IOdictionary engineGeometry
(
    IOobject
    (
        "engineGeometry",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);


dictionary meshParametersDict(engineGeometry.subDict("Op2sPortsParameters"));

Switch meshPorts(meshParametersDict.lookup("meshPorts"));
Switch meshCylinder(meshParametersDict.lookup("meshCylinder"));
Switch meshNozzles(meshParametersDict.lookup("meshNozzles"));

Switch createACMIBaffles(meshParametersDict.lookup("createACMIBaffles"));
Switch createPistonLayerZones(meshParametersDict.lookup("createPistonLayerZones"));
Switch refineMesh(meshParametersDict.lookup("refineMesh"));

scalar bore(dimensionedScalar(engineGeometry.lookup("bore")).value());
scalar stroke(dimensionedScalar(engineGeometry.lookup("stroke")).value());

scalar boreTol(readScalar(meshParametersDict.lookup("boreTol")));

word fullGeometryCaseName(meshParametersDict.lookup("fullGeometryCaseName"));

fileName path = args.rootPath()+"/"+args.globalCaseName();





