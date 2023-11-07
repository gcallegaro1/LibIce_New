//- Create Fuel1 mixture fraction defined with respect only to Fuel1 + Air (without Fuel2 and EGR)
volScalarField ZFuelPure1
(
    IOobject
    (
        "ZFuelPure1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z
);

//- Create Fuel2 mixture fraction defined with respect only to Fuel2 + Air (without Fuel1 and EGR)
volScalarField ZFuelPure2
(
    IOobject
    (
        "ZFuelPure2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z
);

fields.add(ZFuelPure1);
fields.add(ZFuelPure2);


//- Create coeffForFuel1 field to monitor the correction for ZFuelPure1 calculation
volScalarField coeffForFuel1
(
    IOobject
    (
        "coeffForFuel1",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Create coeffForFuel2 field to monitor the correction for ZFuelPure1 calculation
volScalarField coeffForFuel2
(
    IOobject
    (
        "coeffForFuel2",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

