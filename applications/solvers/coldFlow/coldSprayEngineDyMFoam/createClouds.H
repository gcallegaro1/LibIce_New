
/*
volScalarField filmHeight
(
    IOobject
    (
        "sprayCloud:filmHeight",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimMass, 0.0)
);

volScalarField oldMassImpingementRate
(
    IOobject
    (
        "sprayCloud:oldMassImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimensionSet(1, -2, -1, 0, 0, 0, 0), 0)
    
);

volVectorField oldMomentumImpingementRate
(
    IOobject
    (
        "sprayCloud:oldMomentumImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector(dimensionSet(1, -1, -2, 0, 0, 0, 0), vector::zero)
);

volScalarField oldThermalImpingementRate
(
    IOobject
    (
        "sprayCloud:oldThermalImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimensionSet(2, 0, -3, 0, 0, 0, 0), 0.0)
);

volScalarField massImpingementRate
(
    IOobject
    (
        "sprayCloud:massImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimensionSet(1, -2, -1, 0, 0, 0, 0), 0)
    
);

volVectorField momentumImpingementRate
(
    IOobject
    (
        "sprayCloud:momentumImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector(dimensionSet(1, -1, -2, 0, 0, 0, 0), vector::zero)
);

volScalarField thermalImpingementRate
(
    IOobject
    (
        "sprayCloud:thermalImpingementRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimensionSet(2, 0, -3, 0, 0, 0, 0), 0.0)
);

*/

Info<< "\nConstructing reacting cloud" << endl;
basicSprayCloud parcels
(
    "sprayCloud",
    rho,
    U,
    g,
    slgThermo
);
