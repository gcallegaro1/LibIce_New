
Info<< "Creating the unstrained laminar flame speed\n" << endl;
autoPtr<laminarFlameSpeed> unstrainedLaminarFlameSpeed
(
    laminarFlameSpeed::New(Tu, p, Z)
);

Info<< "Reading strained laminar flame speed field Su\n" << endl;
volScalarField Su
(
    IOobject
    (
        "Su",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimVelocity, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField I0
(
    IOobject
    (
        "I0",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

forAll(I0, celli)
{
    I0[celli] = 1.0;
}

volScalarField Eqvr
(
    IOobject
    (
        "Eqvr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField actualEGR
(
    IOobject
    (
        "actualEGR",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

label o2Index = -1;
label co2Index = -1;
label n2Index = -1;
label h2oIndex = -1;
label fuelIndex = -1;

forAll(Y, i)
{
    if(Y[i].name() == "O2") o2Index = i;
    if(Y[i].name() == "N2") n2Index = i;
    if(Y[i].name() == "CO2") co2Index = i;
    if(Y[i].name() == "H2O") h2oIndex = i;
    if(Y[i].name() == fuelNames[0]) fuelIndex = i;
}


volScalarField flameThickness
(
    IOobject
    (
        "flameThickness",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimLength, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField Xi
(
    IOobject
    (
        "Xi",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField XiEqStar
(
    IOobject
    (
        "XiEqStar",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);


scalar XiShapeCoef = 1.0;

if(combustionProperties.found("XiShapeCoef"))
{
    XiShapeCoef = readScalar(combustionProperties.lookup("XiShapeCoef"));
}

scalar XiCoef = 0.6145;
scalar XiW1Coef = 0.8878;
scalar XiW2Coef = 0.4;

if(combustionProperties.found("XiCoef"))
{
    XiCoef = readScalar(combustionProperties.lookup("XiCoef"));
}

if(combustionProperties.found("XiW1Coef"))
{
    XiW1Coef = readScalar(combustionProperties.lookup("XiW1Coef"));
}

if(combustionProperties.found("XiW2Coef"))
{
    XiW2Coef = readScalar(combustionProperties.lookup("XiW2Coef"));
}

scalar Cg = 0.28;

if(combustionProperties.found("Cg"))
{
    Cg = readScalar(combustionProperties.lookup("Cg"));
}

volScalarField b
(
    IOobject
    (
        "b",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

fields.add(b);


word SuModel
(
    combustionProperties.lookup("SuModel")
);

dimensionedScalar sigmaExt
(
    combustionProperties.lookup("sigmaExt")
);

word XiModel
(
    combustionProperties.lookup("XiModel")
);

word XiEqStarModel
(
    combustionProperties.lookup("XiEqStarModel")
);


dimensionedScalar uPrimeCoef
(
    combustionProperties.lookup("uPrimeCoef")
);

scalar b1Peters = 2.0;

if(combustionProperties.found("b1Peters"))
{
    b1Peters = readScalar(combustionProperties.lookup("b1Peters"));
}

scalar CSIgn = 2.0;

if(combustionProperties.found("CSIgn"))
{
    CSIgn = readScalar(combustionProperties.lookup("CSIgn"));
}

dimensionedScalar XiIgn("one", dimless, 1.0);
dimensionedScalar stretch("one", dimless, 1.0);

scalar Le = 1.0;        //- Lewis number
scalar Tact = 0.0;      //- Activation temperature

word stretchModelType
(
    combustionProperties.lookup("stretchModelType")
);

Switch stretchModel("off");
scalar stretchBLLCoeff = 1.0;
if(combustionProperties.found("stretchModel"))
{
    stretchModel = Switch(combustionProperties.lookup("stretchModel"));
    if(stretchModel)
    {
        stretch.value() = 0.0;
        Info << "Flame Stretch will be considered by using the " << stretchModelType << " model." << endl;

        stretchBLLCoeff = readScalar(combustionProperties.lookup("stretchBLLCoeff"));
    }
}

Switch LewisNumbModel("off");
scalar LeExp = 0.0;

if(combustionProperties.found("LewisNumbModel"))
{
    LewisNumbModel = Switch(combustionProperties.lookup("LewisNumbModel"));
    LeExp = readScalar(combustionProperties.lookup("LeExp"));
}

//- Integral length scale
volScalarField lTurb
(
    IOobject
    (
        "lTurb",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("lTurb", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Integral Reynolds number
volScalarField ReL
(
    IOobject
    (
        "ReL",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("ReL", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Kolmogorov length scale
volScalarField Eta
(
    IOobject
    (
        "Eta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Eta", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);


volScalarField Reta
(
    IOobject
    (
        "Reta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("reta", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Flame thickness
volScalarField deltaL0
(
    IOobject
    (
        "deltaL0",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("deltaL0", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Length ratio
volScalarField lengthRatio
(
    IOobject
    (
        "lengthRatio",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("lengthRatio", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Flame regime
volScalarField flameRegime
(
    IOobject
    (
        "flameRegime",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("flameRegime", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

scalar wrinklingFactor = 1.0;

Switch includeMixtureFractionVarianceOnSu(false);
if(combustionProperties.found("includeMixtureFractionVarianceOnSu"))
{
    includeMixtureFractionVarianceOnSu = Switch(combustionProperties.lookup("includeMixtureFractionVarianceOnSu"));
}

bool setTIgnition = false;
scalar tIgnition = 0;

scalar cTrans = 0.999;
if(combustionProperties.found("cTrans"))
{
    cTrans = readScalar(combustionProperties.lookup("cTrans"));
}

scalar cTransForBImpl = 0.04;

scalar pctIgnitedMass(readScalar(combustionProperties.lookup("pctIgnitedMass")));

bool ignited = false;

//- Flame regime
volScalarField flameIndex
(
    IOobject
    (
        "flameIndex",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("flameIndex", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

Switch sustainedPremixedFlame = false;
label nConsecutiveItersSF = 0;
label nIterForSustainedFlame = readLabel(combustionProperties.lookup("nIterForSustainedFlame"));

scalar deltaCPremixedFlame = 1e-3;

dictionary autoIgnition(combustionProperties.subDict("autoIgnition"));

labelList ignitionCells(0);
vectorField ignitionLocations(0);
scalar ignitionStrength(readScalar(autoIgnition.lookup("ignitionStrength")));
scalar ignitionDuration(readScalar(autoIgnition.lookup("ignitionDuration")));
scalar ignitionTime(GREAT);
scalar ignitionThreshold(readScalar(autoIgnition.lookup("ignitionThreshold")));
scalar ignitionVolume = 0;
bool setIgnitionLocations = false;

// data for transition from laminar to turbulent flame

dimensionedScalar flameRadius("r", dimLength, 0.0);
dimensionedScalar flameRadius0("r0", dimLength, 0.0);

scalar cVol(readScalar(autoIgnition.lookup("cVol")));
vector ignitionCenter(0,0,0);

dimensionedScalar dfrdt("zero", dimVelocity, 0.0);