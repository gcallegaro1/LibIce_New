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

