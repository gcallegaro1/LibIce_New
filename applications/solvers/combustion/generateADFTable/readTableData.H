IOdictionary chemistryProperties
(
    IOobject
    (
        "chemistryProperties",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);


scalarField interpolatedC(fLibrary->cInterval());
if(tableGenDict.found("cValues"))
{
    tableGenDict.lookup("cValues") >> interpolatedC;
}


scalarField zInterval(fLibrary->zInterval());
scalarField z2Interval(tableGenDict.lookup("z2Values"));

scalarField tInterval(fLibrary->tInterval());

if(tableGenDict.found("tValues"))
{
    tableGenDict.lookup("tValues") >> tInterval;
}

if(tableGenDict.found("nTValues"))
{
    label tIntervalSize = readLabel(tableGenDict.lookup("nTValues"));
    tInterval.setSize(tIntervalSize);
    forAll(tInterval, it)
    {
        word curEntry = "tValue"+Foam::name(it);
        tInterval[it] = readScalar(tableGenDict.lookup(curEntry));
    }

    Info << "tInterval is  = " << tInterval << endl;
}

scalar TMinForChemistry = min(tInterval);

if(tableGenDict.found("TMinForChemistry"))
{
    TMinForChemistry = readScalar(tableGenDict.lookup("TMinForChemistry"));
    Info << "TMinForChemistry " << TMinForChemistry << endl;
}

scalarField pInterval(fLibrary->pInterval());

if(tableGenDict.found("pValues"))
{
    tableGenDict.lookup("pValues") >> pInterval;
}


if(tableGenDict.found("nPValues"))
{
    label pIntervalSize = readLabel(tableGenDict.lookup("nPValues"));
    pInterval.setSize(pIntervalSize);
    forAll(pInterval, ip)
    {
        word curEntry = "pValue"+Foam::name(ip);
        pInterval[ip] = readScalar(tableGenDict.lookup(curEntry));
    }

    Info << "pInterval is  = " << pInterval << endl;

}


scalarField ChiInterval(tableGenDict.lookup("ChiValues"));
// scalarField cInterval(0);

Switch freezeFuelTemperature(false);

Switch inertMinMaxZ(true);

if(tableGenDict.found("inertMinMaxZ"))
{
    inertMinMaxZ = Switch(tableGenDict.lookup("inertMinMaxZ"));
}

Switch tabulateEnthalpy(false);

if(tableGenDict.found("tabulateEnthalpy"))
{
    tabulateEnthalpy = Switch(tableGenDict.lookup("tabulateEnthalpy"));
}

Switch writeOutputData(true);

if(tableGenDict.found("writeOutputData"))
{
    writeOutputData = Switch(tableGenDict.lookup("writeOutputData"));
}

scalar tollConvCOCO2 = 1e-5;
if(tableGenDict.found("tollConvCOCO2"))
{
    tollConvCOCO2 = readScalar(tableGenDict.lookup("tollConvCOCO2"));
}

Switch useAutomaticConvergence(true);

if(tableGenDict.found("useAutomaticConvergence"))
{
    useAutomaticConvergence = Switch(tableGenDict.lookup("useAutomaticConvergence"));
}

word whatToTabulate("species");
word progressVariableType(chemistryProperties.lookup("progressVariableType"));
dictionary progressVariableDict(chemistryProperties.subDict(progressVariableType+"Coeffs"));

if(progressVariableDict.found("whatToTabulate"))
{
    whatToTabulate = word(progressVariableDict.lookup("whatToTabulate"));
}

if(whatToTabulate == "species")
{
    Info << "progress variable based on chemical species will be tabulated" << endl;
}
else if(whatToTabulate == "sensibleEnthalpy")
{
    Info << "progress variable based on sensible enthalpy will be tabulated" << endl;
}
else if(whatToTabulate == "h298")
{
    Info << "progress variable based on enthalpy at 298 K will be tabulated" << endl;
}
else if(whatToTabulate == "GibbsEnergy")
{
    Info << "progress variable based on enthalpy at 298 K will be tabulated" << endl;
}
else
{
    FatalErrorIn("Tabulation based on ") << whatToTabulate << " is not possible, valid entries are "
    << "\n" << "species"
    << "\n" << "sensibleEnthalpy"
    << "\n" << "h298" << abort(FatalError);
}

Switch assumeMixingLine(fLibrary->assumeMixingLine());
scalar tFuelMixingLine(fLibrary->TFuelMixingLine());

scalar Tfuel = tFuelMixingLine;

label nVirtualSpecies(readLabel(tableGenDict.lookup("nVirtualSpecies")));

if
(
    nVirtualSpecies != 7
    &&
    nVirtualSpecies != 5
)
{
    FatalErrorIn("Unknown tabulation method based on ") << nVirtualSpecies << " virtual species" << abort(FatalError);
}

scalar dTdZThreshold
(
   readScalar(tableGenDict.lookup("dTdZThreshold"))
);

scalar minChiStMeanFroz
(
   readScalar(tableGenDict.lookup("minChiStMeanFroz"))
);

scalar deltaTForOutputVectors(readScalar(tableGenDict.lookup("deltaTForOutputVectors")));

label nIterForOutputVectors = max(1, deltaTForOutputVectors/runTime.deltaTValue());
Info << "nIterForOutputVectors = " << nIterForOutputVectors << endl;

//scalar timeForConvergenceCheck(readScalar(tableGenDict.lookup("timeForConvergenceCheck")));

scalar TMinForFlamelet = min(tInterval);

if(tableGenDict.found("TMinForFlamelet"))
{
    TMinForFlamelet = readScalar(tableGenDict.lookup("TMinForFlamelet"));
}

Switch useHomogeneousTable(tableGenDict.lookup("useHomogeneousTable"));


scalar PVForFullConvergence(readScalar(tableGenDict.lookup("PVForFullConvergence")));

Switch noVarianceAtEquilibrium(false);

if(tableGenDict.found("noVarianceAtEquilibrium"))
{
    noVarianceAtEquilibrium = Switch(tableGenDict.lookup("noVarianceAtEquilibrium"));
}

scalar ATOL(1e-3);
scalar RTOL(1e-2);

if(tableGenDict.found("AbsTol"))
{
    ATOL = readScalar(tableGenDict.lookup("AbsTol"));
}

if(tableGenDict.found("RelTol"))
{
    RTOL = readScalar(tableGenDict.lookup("RelTol"));
}

scalar tempRelTol(1e-2);
scalar tempAbsTol(1);

if(tableGenDict.found("tempRelTol"))
{
    tempRelTol = readScalar(tableGenDict.lookup("tempRelTol"));
}

if(tableGenDict.found("tempAbsTol"))
{
    tempAbsTol = readScalar(tableGenDict.lookup("tempAbsTol"));
}

//scalar maxDeltaT = readScalar(tableGenDict.lookup("maxDeltaT")); //move to controlDict
scalar initialTimeStep = readScalar(tableGenDict.lookup("initialTimeStep"));

scalar maxDtIncrement = 0.01;
if(tableGenDict.found("maxDtIncrement"))
{
    maxDtIncrement = readScalar(tableGenDict.lookup("maxDtIncrement"));
}

scalar zMaxForChi(1.0);
if(tableGenDict.found("zMaxForChi"))
{
    zMaxForChi = readScalar(tableGenDict.lookup("zMaxForChi"));
}

scalar minDeltaT(readScalar(tableGenDict.lookup("minDt")));
scalar deltaTHomogeneous(readScalar(tableGenDict.lookup("deltaTHomogeneous")));

scalar THomogeneous = -GREAT;

if(tableGenDict.found("THomogeneous"))
{
    THomogeneous = readScalar(tableGenDict.lookup("THomogeneous"));
    Info << "Homogeneous reactor assumption will be assumed for T < " << THomogeneous << " K" << endl;
}
scalar ZMaxForTableGeneration = 0;

if(tableGenDict.found("ZMaxForTableGeneration"))
{
    ZMaxForTableGeneration = readScalar(tableGenDict.lookup("ZMaxForTableGeneration"));
    Info << "Table will be generated assuming max Z =  " << ZMaxForTableGeneration <<  endl;
}

