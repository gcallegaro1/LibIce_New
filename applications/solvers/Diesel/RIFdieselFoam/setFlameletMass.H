boolList cloneFlamelet(nFlamelets, false);

forAll(cloneFlamelet, kk)
{
    cloneFlamelet[kk] = flamelets[curFlameletIndex]().cloning();
}

Switch cloneFirstFlamelet(chemistry.lookupOrDefault("cloneFirstFlamelet", false));


scalarField flameletMass(nFlamelets, 0.0);

scalarField flameletWeightingFactors(nFlamelets, 0.0);

scalarField minFuelVapInFlamelet(nFlamelets, 0.0);

if(!multiHoleSpray)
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
else
{

    label kFlamelet = 0;

    for(label kk = 0; kk < parentNozzles.size(); kk++)
    {
        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {
            flameletWeightingFactors[kFlamelet] = 1.0 / nFlameletsPerInjector[kk];
            kFlamelet++;
        }
    }

}

if(chemistry.found("flameletWeightingFactors"))
{

    flameletWeightingFactors = scalarField(chemistry.lookup("flameletWeightingFactors"));

	if(!multiHoleSpray)
	{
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
	else
	{
		label kFlamelet = 0;

		for(label kk = 0; kk < parcels.injectors().size(); kk++)
		{

			scalar totalMassPerFlamelet = 0.0;

			for(label jj = 0; jj < parentNozzles.size(); jj++)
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

}

if(!multiHoleSpray)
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
else
{

    label kFlamelet = 0;

    for(label kk = 0; kk < parentNozzles.size(); kk++)
    {

        if(kk != 0)
        {
            cloneFlamelet[kFlamelet] = cloneFirstFlamelet;
        }

        scalar mInj = parcels.injectors()[parentNozzles[kk]].massTotal(); // * flameletWeightingFactors[kFlamelet] ;
        forAll(childNozzles[kk], jj)
        {
            mInj += parcels.injectors()[childNozzles[kk][jj]].massTotal();
        }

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

if(!multiHoleSpray)
{
    label fIndex = 0;

    forAll(nFlameletsPerInjector, kk)
    {
        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {
            flameletInjectorAddressing[fIndex] = kk;
            fIndex++;
        }
    }
}
else
{
    label fIndex = 0;

    forAll(nFlameletsPerInjector, kk)
    {
        for(label jj = 0; jj < nFlameletsPerInjector[kk]; jj++)
        {
            flameletInjectorAddressing[fIndex] = parentNozzles[fIndex];
            fIndex++;
        }
    }
}

Info << "flameletInjectorAddressing = " << flameletInjectorAddressing << endl;

boolList clonedFlamelet(nFlamelets, false);

label curParentHole = 0;
