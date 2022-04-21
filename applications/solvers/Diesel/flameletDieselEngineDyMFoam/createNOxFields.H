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

/*gasMixtureProperties O2Poll(NOdata.subDict("O2"));
gasMixtureProperties N2Poll(NOdata.subDict("N2"));
gasMixtureProperties OPoll(NOdata.subDict("O"));
gasMixtureProperties NPoll(NOdata.subDict("N"));
gasMixtureProperties OHPoll(NOdata.subDict("OH"));
gasMixtureProperties HPoll(NOdata.subDict("H"));
gasMixtureProperties NOPoll(NOdata.subDict("NO"));

scalar preExpR1(0.3);
if(NOdata.found("preExpR1"))
{
    preExpR1 = readScalar(NOdata.lookup("preExpR1"));
}

gasMixtureProperties Zeldovich1
(
    N2Poll + OPoll == NOPoll + NPoll
);

gasMixtureProperties Zeldovich1Rev
(
    NOPoll + NPoll == N2Poll + OPoll
);

gasMixtureProperties Zeldovich2
(
    NPoll + O2Poll == NOPoll + OPoll
);

gasMixtureProperties Zeldovich3
(
    NPoll + OHPoll == NOPoll + HPoll
);
*/

gasHThermoPhysics O2Poll("O2Poll", gasHThermoPhysics(NOdata.subDict("O2")));
gasHThermoPhysics N2Poll("N2Poll", gasHThermoPhysics(NOdata.subDict("N2")));
gasHThermoPhysics OPoll("OPoll", gasHThermoPhysics(NOdata.subDict("O")));
gasHThermoPhysics NPoll("NPoll", gasHThermoPhysics(NOdata.subDict("N")));
gasHThermoPhysics OHPoll("OHPoll", gasHThermoPhysics(NOdata.subDict("OH")));
gasHThermoPhysics HPoll("HPoll", gasHThermoPhysics(NOdata.subDict("H")));
gasHThermoPhysics NOPoll("NOPoll", gasHThermoPhysics(NOdata.subDict("NO")));

scalar preExpR1(0.3);
if(NOdata.found("preExpR1"))
{
    preExpR1 = readScalar(NOdata.lookup("preExpR1"));
}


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

