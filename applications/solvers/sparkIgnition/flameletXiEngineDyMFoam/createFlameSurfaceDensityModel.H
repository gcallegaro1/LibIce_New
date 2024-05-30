

Info<< "Creating the unstrained laminar flame speed\n" << endl;
#ifdef _SACISolver
autoPtr<laminarFlameSpeed> unstrainedLaminarFlameSpeed
(
    laminarFlameSpeed::New(TuFresh, p, Z)
);
#else
autoPtr<laminarFlameSpeed> unstrainedLaminarFlameSpeed
(
    laminarFlameSpeed::New(Tu, p, Z)
);
#endif

Info<< "Reading strained laminar flame speed field Su" << endl;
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
Info << "READ Su, max = " << max(Su).value() << ", min = " << min(Su).value() << "\n" << endl;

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
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);
forAll(I0, celli)
{
    I0[celli] = 1.0;
}
Info << "created I0, max = " << max(I0).value() << ", min = " << min(I0).value() << endl;


dimensionedScalar XiIgnition("one", dimless, 1.0);

//- Initialize XiIgnition as the wrinklingFactor, in case of restart
if(ignitionVariablesDict.found("wrinklingFactor"))
{
    XiIgnition.value() = readScalar(ignitionVariablesDict.lookup("wrinklingFactor"));
}

ignition ign(combustionProperties, runTime, mesh);

scalar cVol = 2.0;

readScalar(combustionProperties.lookup("cVol"));

if(combustionProperties.found("cVol"))
{
    cVol = readScalar(combustionProperties.lookup("cVol"));
}

scalar cTrans = 0.5;
if(combustionProperties.found("cTrans"))
{
    cTrans = readScalar(combustionProperties.lookup("cTrans"));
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
        IOobject::NO_WRITE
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
        IOobject::READ_IF_PRESENT,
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
    Info << "XiCoef = " << XiCoef << endl;
}

if(combustionProperties.found("XiW1Coef"))
{
    XiW1Coef = readScalar(combustionProperties.lookup("XiW1Coef"));
}

if(combustionProperties.found("XiW2Coef"))
{
    XiW2Coef = readScalar(combustionProperties.lookup("XiW2Coef"));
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



scalar a4Peters = 0.78;
if(combustionProperties.found("a4Peters"))
{
    a4Peters = readScalar(combustionProperties.lookup("a4Peters"));
}


scalar b3Peters = 0.78;
if(combustionProperties.found("b3Peters"))
{
    b3Peters = readScalar(combustionProperties.lookup("b3Peters"));
}

scalar b1Peters = 2.0;
if(combustionProperties.found("b1Peters"))
{
    b1Peters = readScalar(combustionProperties.lookup("b1Peters"));
}

scalar CSIgn = 1.0;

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

volScalarField Lewis
(
    IOobject
    (
        "Lewis",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);



volScalarField TactCFD
(
    IOobject
    (
        "TactCFD",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimTemperature, 1.0),
    zeroGradientFvPatchScalarField::typeName
);


Switch LESTurbModel("off");

if(combustionProperties.found("LESTurbModel"))
{
    LESTurbModel = Switch(combustionProperties.lookup("LESTurbModel"));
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
        IOobject::NO_WRITE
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
        IOobject::NO_WRITE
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
        IOobject::NO_WRITE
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
        IOobject::NO_WRITE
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
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("deltaL0", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Thermal flame thickness
volScalarField deltaLTherm
(
    IOobject
    (
        "deltaLTherm",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("deltaLTherm", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Mean thermal flame thickness
scalar deltaLThermMean = 0.0;

//- Length ratio
volScalarField lengthRatio
(
    IOobject
    (
        "lengthRatio",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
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
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("flameRegime", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


scalar wrinklingFactor(ignitionVariablesDict.lookupOrDefault("wrinklingFactor", 0.0));
if (ignitionVariablesDict.found("wrinklingFactor"))
{
    Info << " --> Read wrinklingFactor = " << wrinklingFactor << endl; 
}

Switch includeMixtureFractionVarianceOnSu(false);
if(combustionProperties.found("includeMixtureFractionVarianceOnSu"))
{
    includeMixtureFractionVarianceOnSu = Switch(combustionProperties.lookup("includeMixtureFractionVarianceOnSu"));
}

scalar tDelay = 0;
if(combustionProperties.found("tDelay"))
{
    tDelay = readScalar(combustionProperties.lookup("tDelay"));
}


scalar Mac = 1e-2;
if(combustionProperties.found("MarksteinNumber"))
{
    Mac = readScalar(combustionProperties.lookup("MarksteinNumber"));
}

/**********************/

scalar stretch0(0);
scalar lStretch(0);

if(stretchModelType == "semiEmpirical")
{
    stretch0 = readScalar(combustionProperties.lookup("stretch0"));
    lStretch = readScalar(combustionProperties.lookup("lStretch"));
}


vector flameKernelPosition = ign.sites()[0].location();
vector flameKernelVelocity = vector::zero;
label flameKernelCell = -1;
scalar ZAtFlameKernelCell = 0;
scalar SuAtFlameKernelCell = 0;
dictionary interpolationSchemes(combustionProperties.subDict("interpolationSchemes"));

autoPtr<interpolation<vector> > UInterpolator(NULL);

Switch movingKernel(false);
if(combustionProperties.found("movingKernel"))
{
    movingKernel = Switch(combustionProperties.lookup("movingKernel"));
}

Switch includeGasFlow(false);

if(combustionProperties.found("includeGasFlow"))
{
    includeGasFlow = Switch(combustionProperties.lookup("includeGasFlow"));
}

word turbulenceModelType("none");

if(turbulence->found("RASModel"))
{    
    word turbulenceModel(turbulence->lookup("RASModel"));
    turbulenceModelType = turbulenceModel;
}
else
{
    dictionary RASSubDict(turbulence->subDict("RAS"));
    
    word turbulenceModel(RASSubDict.lookup("model"));
    turbulenceModelType = turbulenceModel;
}

volScalarField cT
(
    IOobject
    (
        "cT",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField cTF
(
    IOobject
    (
        "cTF",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    (1.0 - b) * cT
);

scalar cTTrans = 0.5;
if(combustionProperties.found("cTTrans"))
{
    cTTrans = readScalar(combustionProperties.lookup("cTTrans"));
}

scalar clint = 1.0;
if(combustionProperties.found("clint"))
{
    clint = readScalar(combustionProperties.lookup("clint"));
}

volScalarField I0Bray
(
    IOobject
    (
        "I0Bray",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

scalar AI0Bray = 0.117 ;
scalar BI0Bray = -0.784;

if(combustionProperties.found("AI0Bray"))
{
    AI0Bray = readScalar(combustionProperties.lookup("AI0Bray"));
}

if(combustionProperties.found("BI0Bray"))
{
    BI0Bray = readScalar(combustionProperties.lookup("BI0Bray"));
}

Switch includeTurbulentStretchOnSu(false);

if(combustionProperties.found("includeTurbulentStretchOnSu"))
{
    includeTurbulentStretchOnSu = Switch(combustionProperties.lookup("includeTurbulentStretchOnSu"));
}


volScalarField etaDelta
(
    IOobject
    (
        "etaDelta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField ltOverDeltaL
(
    IOobject
    (
        "ltOverDeltaL",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("ltOverDeltaL", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField upOverSL
(
    IOobject
    (
        "upOverSL",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("upOverSL", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField Karlovitz
(
    IOobject
    (
        "Karlovitz",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField KarlovitzBray
(
    IOobject
    (
        "KarlovitzBray",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

Switch BrayStretchOnXi(false);

if(combustionProperties.found("BrayStretchOnXi"))
{
    BrayStretchOnXi = Switch(combustionProperties.lookup("BrayStretchOnXi"));
}

volScalarField Damkohler
(
    IOobject
    (
        "Damkohler",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

Info << "Checking data for imposition of Xi near spark-plug" << endl;

Switch imposeXiInSphere(combustionProperties.lookupOrDefault("imposeXiInSphere", false));
scalar sphereXiEqRadius(0);

Info << "Imposing Xi in Sphere" << endl;

if(imposeXiInSphere)
{

    sphereXiEqRadius = readScalar(combustionProperties.lookup("sphereXiEqRadius"));

    Info << "radius = " << sphereXiEqRadius << endl;

}

Switch limitSuWithKarlovitz(combustionProperties.lookupOrDefault("limitSuWithKarlovitz", false));
scalar KaLimit = GREAT;

if(limitSuWithKarlovitz)
{

    Info << "Su will be limted when ";

    KaLimit = readScalar(combustionProperties.lookup("KaLimit"));

    Info << "Karlovitz higher than = " << KaLimit << endl;
}

Switch useDiffusiveFlameThickness(combustionProperties.lookupOrDefault("useDiffusiveFlameThickness", true));
/*
Switch updateAlphaBetaPDF(true);
if(combustionProperties.found("updateAlphaBetaPDF"))
{
    updateAlphaBetaPDF = Switch(combustionProperties.lookup("updateAlphaBetaPDF"));
}
*/
scalar DaTrans(1e15);
if(combustionProperties.found("DaTrans"))
{
    DaTrans = Switch(combustionProperties.lookup("DaTrans"));
}

scalar CtauEta = 1.0;
if(combustionProperties.found("CtauEta"))
{
    CtauEta = readScalar(combustionProperties.lookup("CtauEta"));
}

Switch useCellZoneForIgnition(false);
word ignitionCellZoneName("noCells");

if(combustionProperties.found("useCellZoneForIgnition"))
{
    useCellZoneForIgnition = Switch(combustionProperties.lookup("useCellZoneForIgnition"));
    ignitionCellZoneName = word(combustionProperties.lookup("ignitionCellZoneName"));
}

Switch igniteJet("false");
scalar jetThreshold(GREAT);
scalar bMinJet(0);
scalar cTurbJet(0.1);

if(combustionProperties.found("igniteJet"))
{
    igniteJet = Switch(combustionProperties.lookup("igniteJet"));
    jetThreshold = readScalar(combustionProperties.lookup("jetThreshold"));
    bMinJet = readScalar(combustionProperties.lookup("bMinJet"));
    cTurbJet = readScalar(combustionProperties.lookup("cTurbJet"));
}

volScalarField RRSplit
(
    IOobject
    (
        "RRSplit",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

Switch verbose(combustionProperties.lookupOrDefault("verbose", true));
