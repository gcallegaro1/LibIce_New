
fileName canteraArrayPath(canteraCaseDir/canteraTableName);

IFstream lfsStream(canteraArrayPath/"arrayLFS");

scalarIOList laminarFlameSpeedTable
(
    IOobject
    (
        "laminarFlameSpeedTable",
        runTime.constant(),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    readCanteraArray(lfsStream, tableSize, eqvInterval, tInterval, pInterval, egrInterval)
);



IFstream deltaLStream(canteraArrayPath/"arrayDeltal");

scalarIOList deltaLTable
(
    IOobject
    (
        "deltaLTable",
        runTime.constant(),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    readCanteraArray(deltaLStream, tableSize, eqvInterval, tInterval, pInterval, egrInterval)
);


