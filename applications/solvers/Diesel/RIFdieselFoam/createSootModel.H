
volScalarField sootRRCFD
(
    IOobject
    (
        "sootRRCFD",
        rho.time().timeName(),
        rho.mesh(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    rho.mesh(),
    dimensionedScalar("zero", dimDensity/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField rhosFvRRCFD
(
    IOobject
    (
        "rhosFvRRCFD",
        rho.time().timeName(),
        rho.mesh(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    rho.mesh(),
    dimensionedScalar("zero", dimDensity/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField cNpRRCFD
(
    IOobject
    (
        "cNpRRCFD",
        rho.time().timeName(),
        rho.mesh(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    rho.mesh(),
    dimensionedScalar("zero", dimMoles/dimVolume/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

autoPtr<sootModel> dieselSoot
(
    sootModel::New
    (
        thermo,
        rho,
        U,
        phi,
        turbulence
    )
);



volScalarField sootTemp("sootTemp",sootCFD);
volScalarField nsootTemp("nsootTemp",nsootCFD);

volScalarField fvTemp("fvTemp",fvCFD);

