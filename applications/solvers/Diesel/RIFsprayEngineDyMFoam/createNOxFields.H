volScalarField YNOPollutant
(
    IOobject
    (
        "YNOPollutant",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField YNO2Pollutant
(
    IOobject
    (
        "YNO2Pollutant",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField YN2OPollutant
(
    IOobject
    (
        "YN2OPollutant",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


volScalarField YNOPollutantCFD
(
    IOobject
    (
        "YNOPollutantCFD",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField YNOCFDRifSource
(
    IOobject
    (
        "YNOCFDRifSource",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


fields.add(YNOPollutant);
fields.add(YNOPollutantCFD);
fields.add(YNOCFDRifSource);

dictionary NOdata(thermo.subDict("NOxData"));

/*
wordList NOxSpecies(NOdata.lookup("NOxSpecies"));

boolList foundNOxSpecies(NOxSpecies.size(), false);

if(virtualFuel)
{
    forAll(NOxSpecies, kk)
    {
        forAll(outputSpecies, jj)
        {
            if(NOxSpecies[kk] == outputSpecies[jj])
            {
                foundNOxSpecies[kk] = true;
            }
        }
    }
}
else
{
    forAll(NOxSpecies, kk)
    {
        forAll(Y, jj)
        {
            if(NOxSpecies[kk] == Y[jj].name())
            {
                foundNOxSpecies[kk] = true;
            }
        }
    }

}

forAll(foundNOxSpecies,kk)
{
    if(foundNOxSpecies[kk] == false)
    {
        FatalErrorIn("Cannot calculate NOx, since species called")
        << NOxSpecies[kk] << "is not found either in the output species or in the chemical mechanism"
        << abort(FatalError);
    }
}
*/

gasHThermoPhysics O2Poll("O2Poll", gasHThermoPhysics(NOdata.subDict("O2")));
gasHThermoPhysics N2Poll("N2Poll", gasHThermoPhysics(NOdata.subDict("N2")));
gasHThermoPhysics OPoll("OPoll", gasHThermoPhysics(NOdata.subDict("O")));
gasHThermoPhysics NPoll("NPoll", gasHThermoPhysics(NOdata.subDict("N")));
gasHThermoPhysics OHPoll("OHPoll", gasHThermoPhysics(NOdata.subDict("OH")));
gasHThermoPhysics HPoll("HPoll", gasHThermoPhysics(NOdata.subDict("H")));
gasHThermoPhysics NOPoll("NOPoll", gasHThermoPhysics(NOdata.subDict("NO")));
gasHThermoPhysics NO2Poll("NO2Poll", gasHThermoPhysics(NOdata.subDict("NO2")));
gasHThermoPhysics N2OPoll("N2OPoll", gasHThermoPhysics(NOdata.subDict("N2O")));

scalar preExpR1(0.3);
if(NOdata.found("preExpR1"))
{
    preExpR1 = readScalar(NOdata.lookup("preExpR1"));
}

/*
Pout << "mm O2 = " << O2Poll.W() << endl;
Pout << "mm N2 = " << N2Poll.W() << endl;
Pout << "mm O = " << OPoll.W() << endl;
Pout << "mm OH = " << OHPoll.W() << endl;
Pout << "mm N = " << NPoll.W() << endl;
Pout << "mm H = " << HPoll.W() << endl;
Pout << "mm NO = " << NOPoll.W() << endl;
*/

typedef species::thermo<janafThermo<perfectGas<specie>>, absoluteEnthalpy>
    thermoReact;

thermoReact Zeldovich1
(
    thermoReact(N2Poll) + thermoReact(OPoll) == thermoReact(NOPoll) + thermoReact(NPoll)
);

thermoReact Zeldovich1Rev
(
    "Z1R",
    thermoReact(NOPoll) + thermoReact(NPoll) == thermoReact(N2Poll) + thermoReact(OPoll)
);

thermoReact Zeldovich2
(
    "Z2F",
    thermoReact(NPoll) + thermoReact(O2Poll) == thermoReact(NOPoll) + thermoReact(OPoll)
);

thermoReact Zeldovich3
(
    "Z3F",
    thermoReact(NPoll) + thermoReact(OHPoll) == thermoReact(NOPoll) + thermoReact(HPoll)
);

label pollO2index = -1;
label pollN2index = -1;
label pollOindex = -1;
label pollOHindex = -1;
label pollHindex = -1;
label pollNOindex = -1;


if(virtualFuel)
{

    forAll(outputSpecies, kk)
    {
        if(outputSpecies[kk] == "O2")
        {
            pollO2index = kk;
        }
        else if(outputSpecies[kk] == "N2")
        {
            pollN2index = kk;
        }
        else if(outputSpecies[kk] == "O")
        {
            pollOindex = kk;
        }
        else if(outputSpecies[kk] == "OH")
        {
            pollOHindex = kk;
        }
        else if(outputSpecies[kk] == "H")
        {
            pollHindex = kk;
        }
        else if(outputSpecies[kk] == "NO")
        {
            pollNOindex = kk;
        }
    }

/*
    Pout << "pollO2index = " << pollO2index << endl;
    Pout << "pollN2index = " << pollN2index << endl;
    Pout << "pollOindex = " << pollOindex << endl;
    Pout << "pollOHindex = " << pollOHindex << endl;
    Pout << "pollHindex = " << pollHindex << endl;
    Pout << "pollNOindex = " << pollNOindex << endl;
*/
    if(pollO2index == -1)
    {
        FatalErrorIn("Cannot calculate NOx, since the O2 species is not declared among the output species, add it in chemistryProperties") << abort(FatalError);
    }
    if(pollN2index == -1)
    {
        FatalErrorIn("Cannot calculate NOx, since the N2 species is not declared among the output species, add it in chemistryProperties") << abort(FatalError);
    }
    if(pollOindex == -1)
    {
        FatalErrorIn("Cannot calculate NOx, since the O species is not declared among the output species, add it in chemistryProperties") << abort(FatalError);
    }
    if(pollOHindex == -1)
    {
        FatalErrorIn("Cannot calculate NOx, since the OH species is not declared among the output species, add it in chemistryProperties") << abort(FatalError);
    }
    if(pollHindex == -1)
    {
        FatalErrorIn("Cannot calculate NOx, since the H species is not declared among the output species, add it in chemistryProperties") << abort(FatalError);
    }
}

