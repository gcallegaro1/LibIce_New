volScalarField c
(
    IOobject
    (
        "c",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("c", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

/*
labelList pvSpeciesInOutput(progressVariableSpecies.size(), -1);

forAll(pvSpeciesInOutput, pvi)
{
    forAll(outputSpecies, osi)
    {
        if(progressVariableSpecies[pvi] == outputSpecies[osi])
        {
            pvSpeciesInOutput[pvi] = osi;
        }
    }
}

forAll(pvSpeciesInOutput, pvi)
{
    if(pvSpeciesInOutput[pvi] == -1)
    {
        FatalErrorIn("Species called ") << progressVariableSpecies[pvi] << " not found in output species, add it" << abort(FatalError);
    }
}
*/

PtrList<scalarField> maxC0(zInterval.size());
forAll(maxC0, kk)
{
    maxC0.set
    (
        kk,
        new scalarField(z2Interval.size(), -GREAT)
    );
}


