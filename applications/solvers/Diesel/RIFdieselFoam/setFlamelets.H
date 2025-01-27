
Info << "Setting flamelets" << endl;

Info << "Current flamelet index is = " << curFlameletIndex << endl;

scalar totFuelI = fvc::domainIntegrate(rho*Fi[curFlameletIndex]).value();

if(twoDSpray)
{
    scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
    totFuelI *= scaleAngle;
}

Info << "Total Fuel in current flamelet = " << totFuelI << endl;

label curInjector = 0;
bool foundInjector = false;
label kk = 0;
label counterFlamelet = curFlameletIndex;

while(!foundInjector)
{
    label curFi = 0;

    Info << "curFi = " << curFi << endl;
    Info << "kk = " << kk << ", nFlameletsPerInjector[kk] = " << nFlameletsPerInjector[kk] << endl;
    Info << "counterFlamelet = " << counterFlamelet << endl;

    while
    (
        curFi != (nFlameletsPerInjector[kk])
        &&
        counterFlamelet != 0
    )
    {
        curFi++;

        counterFlamelet -= 1;
        curInjector = kk;

        Info << "curFi = " << curFi << endl;
        Info << "kk = " << kk << endl;
        Info << "counterFlamelet = " << counterFlamelet << endl;
    }

    Info << "exit here, kk = " << kk << endl;

    if(counterFlamelet == 0)
    {
        foundInjector = true;
    }

    kk++;

}


label nPastFlamelets = 0;
label curFlameletInjector = 0;

if(!multiHoleSpray)
{
	curInjector = flameletInjectorAddressing[curFlameletIndex];

	Info << "Current injector used is " << curInjector << endl;

	for(label kk = 0; kk < curInjector; kk++)
	{
		nPastFlamelets += nFlameletsPerInjector[kk];
	}

	curFlameletInjector = curFlameletIndex - nPastFlamelets;

	Info << "Local flamelet index is " << curFlameletInjector << endl;
}
else
{
	curInjector = flameletInjectorAddressing[parentNozzles[curFlameletIndex]];

	for(label kk = 0; kk < curParentHole; kk++)
	{
		nPastFlamelets += nFlameletsPerInjector[kk];
	}

	curFlameletInjector = curFlameletIndex - nPastFlamelets;

}

scalar injMass = 0;

if(!multiHoleSpray)
{
    injMass = parcels.injectors()[curInjector].massTotal();
}
else
{
    injMass = parcels.injectors()[parentNozzles[curParentHole]].massTotal();
    forAll(childNozzles[curParentHole], ci)
    {
        injMass += parcels.injectors()[childNozzles[curParentHole][ci]].massTotal();
    }
}

if(!multiHoleSpray)
{

	bool newInjector = false;

	Info << "Total Fuel in current flamelet = " << totFuelI << ", total mass in the flamelet = " << flameletMass[curFlameletIndex] << endl;

	if(totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999)
	{
		curFlameletInjector++;
		if(curFlameletInjector >= nFlameletsPerInjector[curInjector])
		{
			newInjector = true;
		}
	}

	bool tryNewFlamelet = false;
	if(totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999)
	{
		tryNewFlamelet = true;
	}

	label newInjectorIndex = curInjector + 1;

	if(newInjector)
	{
		Info << "searching for new injector when creating the new flamelet, curInjector = " << newInjectorIndex << endl;
		if(newInjectorIndex < parcels.injectors().size())
		{
			if(!(runTime.value() >= parcels.injectors()[newInjectorIndex].timeStart()))
			{
				tryNewFlamelet = false;
				Info    << "Flamelet not created, SOI is at = " << runTime.timeToUserTime(parcels.injectors()[curFlameletInjector].timeStart())
						<< ", current time = " << runTime.timeToUserTime(runTime.value()) << " s" << endl;
			}
		}
		else
		{
			tryNewFlamelet = false;
			Info << "Flamelet not created, maximum number of injections reached" << endl;
		}
	}

	bool newFlamelet = false;

	{

		if
		(
			tryNewFlamelet
	//        totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999
		)
		{
	//      add a new flamelet
			curFlameletIndex++;

			Info << "Adding a new flamelet, current flamelet index is " << curFlameletIndex  << ", nFlamelets = " << nFlamelets << endl;
			newFlamelet = true;

			if(curFlameletIndex < nFlamelets)
			{

				// clone only flamelets belonging to the same injection event

				if(cloneFlamelet[curFlameletIndex])
				{
					Info << "Cloning flamelet " << curFlameletIndex << endl;
					flamelets[curFlameletIndex]().cloneFlamelet(flamelets[curFlameletIndex-1]);
					clonedFlamelet[curFlameletIndex] = true;
					Info << "Flamelet " << curFlameletIndex  << " cloned" << endl;
				}

			}
			else
			{
				Info << "Maximum number of flamelets reached, no more flamelets added" << endl;
				curFlameletIndex--;
			}

		}
	}

	Info << "setting flamelets END" << endl;

}
else
{

	bool newInjector = false;

	Info << "Total Fuel in current flamelet = " << totFuelI << ", total mass in the flamelet = " << flameletMass[curFlameletIndex] << endl;

	if(totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999)
	{
		curFlameletInjector++;
		if(curFlameletInjector >= nFlameletsPerInjector[curInjector])
		{
			newInjector = true;
		}
	}

	bool tryNewFlamelet = false;
	if(totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999)
	{
		tryNewFlamelet = true;
	}

	label newInjectorIndex = curParentHole + 1;

	if(newInjector)
	{
		Info << "searching for new injector when creating the new flamelet, curInjector = " << newInjectorIndex << endl;
		if(newInjectorIndex < parentNozzles.size())
		{
			if(!(runTime.value() >= parcels.injectors()[parentNozzles[newInjectorIndex]].timeStart()))
			{
				tryNewFlamelet = false;
				Info    << "Flamelet not created, SOI is at = "
						<< runTime.timeToUserTime(parcels.injectors()[parentNozzles[curFlameletInjector]].timeStart())
						<< ", current time = " << runTime.timeToUserTime(runTime.value()) << " s" << endl;
			}
		}
		else
		{
			tryNewFlamelet = false;
			Info << "Flamelet not created, maximum number of injections reached" << endl;
		}
	}

	bool newFlamelet = false;

	{

		if
		(
			tryNewFlamelet
	//        totFuelI/(flameletMass[curFlameletIndex]+SMALL) > .999
		)
		{
	//      add a new flamelet
			curFlameletIndex++;

			Info << "Adding a new flamelet, current flamelet index is " << curFlameletIndex  << ", nFlamelets = " << nFlamelets << endl;
			newFlamelet = true;

			if(curFlameletIndex < nFlamelets)
			{

				// clone only flamelets belonging to the same injection event

				if(cloneFlamelet[curFlameletIndex])
				{
					Info << "Cloning flamelet " << curFlameletIndex << endl;
					flamelets[curFlameletIndex]().cloneFlamelet(flamelets[curFlameletIndex-1]);
					clonedFlamelet[curFlameletIndex] = true;
					Info << "Flamelet " << curFlameletIndex  << " cloned" << endl;
				}

			}
			else
			{
				Info << "Maximum number of flamelets reached, no more flamelets added" << endl;
				curFlameletIndex--;
			}

		}
	}

	Info << "setting flamelets - multi-hole - END" << endl;

}

Info << "Flamelet summary" << endl;

for(label kk = 0; kk < nFlamelets; kk++)
{

    if(activeFlamelets[kk])
    {

        scalar massInFlamelet = fvc::domainIntegrate(rho*Fi[kk]).value();

        if(twoDSpray)
        {
            scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
            massInFlamelet *= scaleAngle;
        }

        scalar totFuel = fvc::domainIntegrate(rho*Z).value();

        if(twoDSpray)
        {
            scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
            totFuel *= scaleAngle;
        }

        Info    << "Flamelet " << kk << ", mass = " << massInFlamelet << ", assigned mass = " << flameletMass[kk] << ", w.f. = " << flameletWeightingFactors[kk]
                << ", total fuel = " << totFuel << ", pct = " << massInFlamelet/(totFuel+SMALL) << ", added mass = " << addedMass
                << ", Z conservation at " << totFuel/(addedMass+SMALL)*100. << "%" << endl;

    }

}
