IOdictionary chemistryProperties
(
    IOobject
    (
        "chemistryProperties",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);


scalarField interpolatedC(fLibrary->cInterval());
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

Switch freezeFuelTemperature(tableGenDict.lookup("freezeFuelTemperature"));

//scalar forcedIgnitionTime(readScalar(tableGenDict.lookup("forcedIgnitionTime")));

//scalar effComb(readScalar(tableGenDict.lookup("effComb")));
//scalar minDTempForIgnition(readScalar(tableGenDict.lookupOrDefault("minDTempForIgnition")));


//Info << "Table resolution data\n" << "DT = " << deltaTemp << " K\nDZ = " << deltaZ << "\nDP = " << deltaP/1e5 << " bar" << endl;

Switch freezeCAtMaxTemperature(false);

if(tableGenDict.found("freezeCAtMaxTemperature"))
{
    freezeCAtMaxTemperature = Switch(tableGenDict.lookup("freezeCAtMaxTemperature"));
}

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


Switch useAutomaticConvergence(tableGenDict.lookup("useAutomaticConvergence"));

/*Switch useAutomaticExtinction(false);

if(tableGenDict.found("useAutomaticExtinction"))
{
    useAutomaticExtinction = Switch(tableGenDict.lookup("useAutomaticExtinction"));
}*/

scalar minDTempForIgnition(tableGenDict.lookupOrDefault("minDTempForIgnition", 200));
scalar tollMaxTflamelet(tableGenDict.lookupOrDefault("tollMaxTflamelet", 1.0e-10));
scalar tollCIntegral(tableGenDict.lookupOrDefault("tollCIntegral", 1.0e-9));
scalar deltaTForOutputVectors(readScalar(tableGenDict.lookup("deltaTForOutputVectors")));
scalar equivMinForConverge(readScalar(tableGenDict.lookup("equivMinForConverge")));
scalar equivMaxForConverge(readScalar(tableGenDict.lookup("equivMaxForConverge")));
scalar deltaTempForOutputVectors(tableGenDict.lookupOrDefault("deltaTempForOutputVectors", 10));

scalar PVForFullConvergence(readScalar(tableGenDict.lookup("PVForFullConvergence")));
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

//Switch assumeMixingLine(false);
//scalar tFuelMixingLine = 0;

/*if(tableGenDict.found("assumeMixingLine"))
{
    assumeMixingLine = Switch(tableGenDict.lookup("assumeMixingLine"));
    tFuelMixingLine = readScalar(tableGenDict.lookup("tFuelMixingLine"));
}*/
Switch assumeMixingLine(fLibrary->assumeMixingLine());
scalar tFuelMixingLine(fLibrary->TFuelMixingLine());

scalar Tfuel = tFuelMixingLine;

Switch rhoInPvSource(false);
if(tableGenDict.found("rhoInPvSource"))
{
    rhoInPvSource = Switch(tableGenDict.lookup("rhoInPvSource"));
}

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

Switch includeFuelEvaporation(false);
scalarField fuelVolFractions(0);
scalar fuelHl = 0;

if(tableGenDict.found("includeFuelEvaporation"))
{
    includeFuelEvaporation = Switch(tableGenDict.lookup("includeFuelEvaporation"));
}
//scalar endTimeForIgnition(readScalar(tableGenDict.lookup("endTimeForIgnition")));
//scalar ignitionDuration(readScalar(tableGenDict.lookup("ignitionDuration")));
