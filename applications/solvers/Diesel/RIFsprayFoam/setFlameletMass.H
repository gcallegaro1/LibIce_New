Info << "setting flamelet mass" << endl;

boolList cloneFlamelet(nFlamelets, false);

forAll(cloneFlamelet, kk)
{
    cloneFlamelet[kk] = flamelets[curFlameletIndex]().cloning();
}

Switch cloneFirstFlamelet(chemistryProperties.lookupOrDefault("cloneFirstFlamelet", false));


scalarField flameletMass(nFlamelets, 0.0);

scalarField flameletWeightingFactors(nFlamelets, 0.0);

scalarField minFuelVapInFlamelet(nFlamelets, 0.0);

{

    label kFlamelet = 0;

    for(label kk = 0; kk < parcels.injectors().size(); kk++)
    {
        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {
            flameletWeightingFactors[kFlamelet] = 1.0 / nFlameletsPerInjector[kk];
            kFlamelet++;
        }
    }

}

if(chemistryProperties.found("flameletWeightingFactors"))
{

    flameletWeightingFactors = scalarField(chemistryProperties.lookup("flameletWeightingFactors"));

    label kFlamelet = 0;

    for(label kk = 0; kk < parcels.injectors().size(); kk++)
    {

        scalar totalMassPerFlamelet = 0.0;

        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {

            totalMassPerFlamelet += flameletWeightingFactors[kFlamelet];
            kFlamelet++;
        }

        if
        (
            totalMassPerFlamelet < .999
            ||
            totalMassPerFlamelet > 1.001
        )
        {
            FatalErrorIn("For each injector, the sum of weighting factors must be one") << abort(FatalError);
        }

    }

}

{
    label kFlamelet = 0;

    for(label kk = 0; kk < parcels.injectors().size(); kk++)
    {

        if(kk != 0)
        {
            cloneFlamelet[kFlamelet] = cloneFirstFlamelet;
        }

        scalar mInj = parcels.injectors()[kk].massTotal(); // * flameletWeightingFactors[kFlamelet] ;

        minFuelVapInFlamelet[kFlamelet] = minFuelVap;

        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {
            flameletMass[kFlamelet] = mInj* flameletWeightingFactors[kFlamelet];
            kFlamelet++;
        }
    }

}

Info << "flameletMass = " << flameletMass << endl;

labelList flameletInjectorAddressing(nFlamelets, -1);

label fIndex = 0;

forAll(nFlameletsPerInjector, kk)
{
    for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
    {
        flameletInjectorAddressing[fIndex] = kk;
        fIndex++;
    }
}

Info << "flameletInjectorAddressing = " << flameletInjectorAddressing << endl;

boolList clonedFlamelet(nFlamelets, false);
