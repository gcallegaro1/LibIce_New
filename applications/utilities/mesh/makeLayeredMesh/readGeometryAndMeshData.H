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

dictionary meshParametersDict(engineGeometry.subDict("meshParameters"));

//vectorField pistonBowlPoints(meshParametersDict.lookup("pistonBowlPoints"));
vectorField pistonBowlPoints(engineGeometry.lookup("pistonBowlPoints"));

scalar CB(readScalar(meshParametersDict.lookup("CB")));
