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

//fields.add(YNOPollutant);

dictionary NOdata(thermo.subDict("NOxData"));

gasMixtureProperties O2Poll("O2Poll", gasMixtureProperties(NOdata.subDict("O2")));
gasMixtureProperties N2Poll("N2Poll", gasMixtureProperties(NOdata.subDict("N2")));
gasMixtureProperties OPoll("OPoll", gasMixtureProperties(NOdata.subDict("O")));
gasMixtureProperties NPoll("NPoll", gasMixtureProperties(NOdata.subDict("N")));
gasMixtureProperties OHPoll("OHPoll", gasMixtureProperties(NOdata.subDict("OH")));
gasMixtureProperties HPoll("HPoll", gasMixtureProperties(NOdata.subDict("H")));
gasMixtureProperties NOPoll("NOPoll", gasMixtureProperties(NOdata.subDict("NO")));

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

Switch foundAllNOxSpecies = true;

{

    wordList outputSpecies = flamelets().outputSpecies();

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

    Pout << "pollO2index = " << pollO2index << endl;
    Pout << "pollN2index = " << pollN2index << endl;
    Pout << "pollOindex = " << pollOindex << endl;
    Pout << "pollOHindex = " << pollOHindex << endl;
    Pout << "pollHindex = " << pollHindex << endl;
    Pout << "pollNOindex = " << pollNOindex << endl;


    if(pollO2index == -1)
    {
        foundAllNOxSpecies = false;
        WarningIn("Cannot calculate NOx, since the O2 species is not declared among the output species, add it in chemistryProperties") << endl;
    }
    if(pollN2index == -1)
    {
        foundAllNOxSpecies = false;
        WarningIn("Cannot calculate NOx, since the N2 species is not declared among the output species, add it in chemistryProperties") << endl;
    }
    if(pollOindex == -1)
    {
        foundAllNOxSpecies = false;
        WarningIn("Cannot calculate NOx, since the O species is not declared among the output species, add it in chemistryProperties") << endl;
    }
    if(pollOHindex == -1)
    {
        foundAllNOxSpecies = false;
        WarningIn("Cannot calculate NOx, since the OH species is not declared among the output species, add it in chemistryProperties") << endl;
    }
    if(pollHindex == -1)
    {
        foundAllNOxSpecies = false;
        WarningIn("Cannot calculate NOx, since the H species is not declared among the output species, add it in chemistryProperties") << endl;
    }

}

//- NO field including NO produced by the flame front
//  (retrived from laminar flame speed tabulation, hence
//  extracted immeidately after the flame)
volScalarField YNOFlameFront
(
    IOobject
    (
        "YNOFlameFront",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Set variables for YNOPollutant initialization from YNOFlameFront
bool NOInitFromLSFTab(NOdata.lookupOrDefault<bool>("NOInitFromLSFTab", false));
word YNONameFromLSFTab(NOdata.lookupOrDefault<word>("YNONameFromLSFTab", "Y_NO_b"));
if (NOInitFromLSFTab)
{
    if (!NOdata.found("YNONameFromLSFTab"))
    {
        WarningInFunction
            << "The dictionary entry 'YNONameFromLSFTab' "
            << "is not found in the NOxData dictionary, "
            << "assuming 'YNONameFromLSFTab = " << YNONameFromLSFTab << endl;
    }
    else
    {
        Info << "The variable selected for YNOPollutant initialization from "
             << "the LFS table is YNONameFromLSFTab = " << YNONameFromLSFTab << endl;
    }
}

scalar bMinForNOInit(NOdata.lookupOrDefault<scalar>("bMinForNOInit", 0.01));
scalar bMaxForNOInit(NOdata.lookupOrDefault<scalar>("bMaxForNOInit", 0.99));

