
volScalarField ZFuel1
(
    IOobject
    (
        "ZFuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z
);

volScalarField ZFuel2
(
    IOobject
    (
        "ZFuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z
);


volScalarField Z2Fuel1
(
    IOobject
    (
        "Z2Fuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

volScalarField Z2Fuel2
(
    IOobject
    (
        "Z2Fuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);


volScalarField segZ2Fuel1
(
    IOobject
    (
        "segZ2Fuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

volScalarField segZ2Fuel2
(
    IOobject
    (
        "segZ2Fuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ), 
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

fields.add(ZFuel1);
fields.add(ZFuel2);

word fuel1Name = "";
word fuel2Name = "";

label fuel1Index = -1;
label fuel2Index = -1;

word chemistryLibraryType = tableGenDict.lookup("flameletCombustionLibraryType");
bool isDualFuel = false;

if(chemistryLibraryType == "definedPSRDualFuel")
{

    fuel1Name = word(tableGenDict.lookup("fuel1Name"));
    fuel2Name = word(tableGenDict.lookup("fuel2Name"));
    isDualFuel = true;

    forAll(Y, ns)
    {
        if(Y[ns].name() == fuel1Name)
        {
            fuel1Index = ns;
        }
        if(Y[ns].name() == fuel2Name)
        {
            fuel2Index = ns; 
        }
    }
     
    if(fuel1Index == -1 || fuel2Index == -1)
    {
        FatalErrorIn("Cannot find fuel names in the list of the species") << abort(FatalError); 
    }

}

