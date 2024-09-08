
Info << "Setting flamelets" << endl;

Info << "Current flamelet index is = " << curFlameletIndexFuel2 << endl;

scalar totFuelIFuel2 = fvc::domainIntegrate(rho*Fi[curFlameletIndexFuel2]).value();

if(twoDSpray)
{
    scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
    totFuelIFuel2 *= scaleAngle;
}

Info << "Total Fuel in current flamelet = " << totFuelIFuel2 << endl;

Info << "Total Fuel in current flamelet = " << totFuelIFuel2 << ", total mass in the flamelet = " << flameletMassDualFuel[curFlameletIndex] << endl;

bool tryNewFlameletFuel2 = false;
if(totFuelIFuel2/(flameletMassDualFuel[curFlameletIndexFuel2-nFlamelets]+SMALL) > .999)
{
    tryNewFlameletFuel2 = true;
}

bool newFlameletFuel2 = false;

{

    if
    (
        tryNewFlameletFuel2
    )
    {
//      add a new flamelet
        curFlameletIndexFuel2++;

        Info << "Fuel 2: Adding a new flamelet, current flamelet index is " << curFlameletIndexFuel2  << ", nFlamelets = " << nFlameletsFuel2 << endl;
        newFlameletFuel2 = true;

        if(curFlameletIndexFuel2 < nFlameletsFuel2)
        {

            // clone only flamelets belonging to the same injection event

            if(cloneFlamelet[curFlameletIndexFuel2])
            {
                Info << "Fuel 2, Cloning flamelet " << curFlameletIndexFuel2 << endl;
                flamelets[curFlameletIndexFuel2]().cloneFlamelet(flamelets[curFlameletIndexFuel2-1]);
                clonedFlamelet[curFlameletIndexFuel2] = true;
                Info << "Flamelet " << curFlameletIndexFuel2  << " cloned" << endl;
            }

            for(label curf = nFlamelets; curf < nTotalFlamelets; curf++)
            {
                volScalarField::Boundary& Ii = Fi[curf].boundaryFieldRef();
                forAll(nozzlePatchIndexes, idi)
                {
                    if(curf == curFlameletIndexFuel2)
                    {

                        Info << "Fuel 2: setting inlet patch " << mesh.boundary()[nozzlePatchIndexes[idi]].name()
                                << " to 1.0 for flamelet " << curf << endl;

                        if(isA<fixedValueFvPatchScalarField>(Ii[nozzlePatchIndexes[idi]]))
                        {
                            Info << "IS FIXED VALUE, 1.0" << endl;
                            fixedValueFvPatchScalarField& iff  =  dynamic_cast<fixedValueFvPatchScalarField&>(Ii[nozzlePatchIndexes[idi]]);
                            //const ConeInjection<CloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<CloudType>&>(cdb.injectors()[injectorI]);
                            iff = 1.0 ; //dimensionedScalar("zero", dimless, 1.0);
                            Ii[nozzlePatchIndexes[idi]] == 1.0;
                            //Info << Fi[curf].boundaryField()[nozzlePatchIndexes[idi]];

                        }

                        //Ii[nozzlePatchIndexes[idi]] = 1.0;

                    }
                    else
                    {

                        Info << "Fuel 2: setting inlet patch " << mesh.boundary()[nozzlePatchIndexes[idi]].name()
                                << " to 0.0 for flamelet " << curf << endl;

                        if(isA<fixedValueFvPatchScalarField>(Ii[nozzlePatchIndexes[idi]]))
                        {
                            Info << "IS FIXED VALUE, 0.0" << endl;
                            fixedValueFvPatchScalarField& iff  =  dynamic_cast<fixedValueFvPatchScalarField&>(Ii[nozzlePatchIndexes[idi]]);
                            //const ConeInjection<CloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<CloudType>&>(cdb.injectors()[injectorI]);
                            iff = 0; // dimensionedScalar("zero", dimless, 0.0);
                            Ii[nozzlePatchIndexes[idi]] == 0.0;

                            //Info << Fi[curf].boundaryField()[nozzlePatchIndexes[idi]];

                        }

                    }
                    //If[curf].correctBoundaryConditions();
                }
            }
        }
        else
        {
            Info << "Maximum number of flamelets reached, no more flamelets added" << endl;
            curFlameletIndexFuel2--;
        }

    }
}

Info << "setting flamelets END" << endl;


Info << "Flamelet summary" << endl;

for(label kk = 0; kk < nTotalFlamelets-nFlamelets; kk++)
{

    if(activeFlamelets[kk+nFlamelets])
    {

        scalar massInFlamelet = fvc::domainIntegrate(rho*Fi[kk+nFlamelets]).value();

        if(twoDSpray)
        {
            scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
            massInFlamelet *= scaleAngle;
        }

        scalar totFuel = fvc::domainIntegrate(rho*ZFuel2).value();

        if(twoDSpray)
        {
            scalar scaleAngle = 2.0*constant::mathematical::pi/angleOfWedge;
            totFuel *= scaleAngle;
        }

        Info    << "Fuel 2, Flamelet " << kk+nFlamelets << ", mass = " << massInFlamelet << ", assigned mass = " << flameletMassDualFuel[kk] << ", w.f. = "
                << ", total fuel = " << totFuel << ", pct = " << massInFlamelet/(totFuel+SMALL) << ", added mass = " << addedMass
                << ", Z conservation at " << totFuel/(addedMass+SMALL)*100. << "%" << endl;

    }

}
