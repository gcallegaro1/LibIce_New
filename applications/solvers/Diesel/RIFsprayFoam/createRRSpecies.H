wordList pollutantSpecies(0);

if(chemistryProperties.found("pollutantSpecies"))
{
    pollutantSpecies = wordList(chemistryProperties.lookup("pollutantSpecies"));
}

forAll(flamelets, nf)
{
    flamelets[nf]().setRRCFDIndexes(pollutantSpecies);
}


PtrList<volScalarField> YPollutants(pollutantSpecies.size());

forAll(YPollutants, ns)
{
    YPollutants.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "YPollutant"+pollutantSpecies[ns],
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

labelList RRSpeciesIndex(pollutantSpecies.size(), -1);

forAll(flameletNames, kk)
{
    forAll(pollutantSpecies, jj)
    {
        if(flameletNames[kk] == pollutantSpecies[jj])
        {
            RRSpeciesIndex[jj] = kk;
        }
    }
}
