    scalarField fuelMassFuel2(nFlameletsFuel2, 0.0);

    forAll(fuelMassFuel2, kk)
    {
        fuelMassFuel2[kk] = fvc::domainIntegrate(Fi[kk+nFlamelets]*rho).value();
    }

    forAll(activeFlamelets, kk)
    {
        activeFlamelets[kk] = flamelets[kk]().isActive(Fi[kk]);
    }

    forAll(activeFlamelets, kk)
    {
        reduce(activeFlamelets[kk], orOp<bool>());
    }

    scalar maxZFuel2 = max(ZFuel2.internalField()).value();
    reduce(maxZFuel2, maxOp<scalar>());

    scalarField IfMaxZFuel2(nFlameletsFuel2, 0);

    forAll(rho, celli)
    {
        for(label nf = nFlamelets; nf < nTotalFlamelets; nf++)
        {
            if(activeFlamelets[nf] && If[nf][celli] > 1e-3)
            {
                if(IfMaxZFuel2[nf] < ZGlobal[celli])
                {
                    IfMaxZFuel2[nf] = ZGlobal[celli];
                }
            }
        }
    }

    reduce(IfMaxZFuel2, maxOp<scalarField>());

    Info << "ZFuel2 max is : " << maxZFuel2 << endl;
    for(label nf = nFlamelets; nf < nFlameletsFuel2; nf++)
    {
        Info << "Flamelet: " << nf << ", max Z is = " << IfMaxZFuel2[nf] << endl;
    }

    if((fvc::domainIntegrate(rho*Z).value()) > minFuelVap)
    {
        sdr[nFlamelets]().computeChiSt();
    }

    scalar totEvaporatedFuel2 = fvc::domainIntegrate(rho*ZFuel2).value();

    updateAlphaAndBeta(alphaPDF, betaPDF, ZGlobal, Z2);

    for(label nf = nFlamelets; nf < nTotalFlamelets; nf++)
    {

        if(activeFlamelets[nf] || clonedFlamelet[nf])
        {

            flameletAge[nf] += runTime.deltaTValue();

            sdr[nf]().computeFz();

            Info << "Computing stoichiometric scalar dissipation rate field for flamelet " << nf << endl;
            const volScalarField& chiStMean = sdr[nf]().ChiSt();
            Info << "Computing mean stoichiometric scalar dissipation rate for flamelet " << nf << endl;

            if(sprayCellsOnChiSt)
            {
                if(nf == 0)
                {
                    ChiStMean[nf] = sdr[nf]().ChiStMean(chiStMean);
                }
                else
                {
                    if(flameletAge[nf] > minFlameletAge)
                    {
                        ChiStMean[nf] = sdr[nf]().ChiStMean(chiStMean);
                    }
                    else
                    {
                        ChiStMean[nf] = sdr[nf-1]().ChiStMean(chiStMean);
                    }
                }
            }
            else
            {
                if(nf == 0)
                {
                    ChiStMean[nf] = sdr[nf]().ChiStMean(chiStMean, sprayCells);
                }
                else
                {
                    if(flameletAge[nf] > minFlameletAge)
                    {
                        ChiStMean[nf] = sdr[nf]().ChiStMean(chiStMean, sprayCells);
                    }
                    else
                    {
                        ChiStMean[nf] = sdr[nf-1]().ChiStMean(chiStMean, sprayCells);
                    }
                }
            }
            
            /*            
            if(runTime.value() < lastEOI)
            {
                lastChiStBeforeEOI[nf] = ChiStMean[nf];
            }

            if(runTime.value() >= lastEOI && freezeChiAtEOI)
            {
                ChiStMean[nf] = lastChiStBeforeEOI[nf];
            }
            */
            
            if(ChiStMean[nf] > ChiMax)
            {
                ChiMax = ChiStMean[nf];
            }


            ChiStOutput[nf] = ChiStMean[nf];
            Info << "ChiStMean = " << ChiStMean[nf] << endl;

            Info << "Flamelet " << nf << ", fuel mass = " << fuelMassFuel2[nf-nFlamelets] << ", minFuelVap = " << minFuelVap << endl;

            bool flameletSolved = false;

            Info << "totEvaporatedFuel = " << totEvaporatedFuel2 << ", minEvaporatedMass = " << minEvaporatedMass << endl;

            if(totEvaporatedFuel2 > minEvaporatedMass)
            {
                if(ChiMax > minChiForFlamelet)
                {

                    Info << "Chi = " << ChiMax << ", minChiForF = " << minChiForFlamelet << endl;

                    Info << "fuelMass[nf] = " << fuelMassFuel2[nf-nFlamelets] << ", minFuelVapInFlameletDualFuel[nf] = " << minFuelVapInFlameletDualFuel[nf-nFlamelets] << endl;

                    if(fuelMassFuel2[nf-nFlamelets] > minFuelVapInFlameletDualFuel[nf-nFlamelets]-SMALL)
                    {
                        Info << "Solving flamelet " << nf << ", ZMax = " << IfMaxZFuel2[nf] << ", age is " << flameletAge[nf] << " s" << ", min age = " << minFlameletAge << endl;
                        flameletSolved = true;
                        flamelets[nf]().updateMixingFieldDistribution(ChiStMean[nf], IfMaxZFuel2[nf]);
                        flamelets[nf]().evolveRegion();
                    }
                    else
                    {
                        // clone flamelet until it reaches the correct amount of mass
                        if(nf == curFlameletIndexFuel2 && cloneFlamelet[curFlameletIndexFuel2])
                        {
                            Info << "cloning flamelet " << nf << " since its mass is still less than " << minFuelVapInFlameletDualFuel[nf-nFlamelets] << " kg" << endl;
                            flamelets[curFlameletIndex]().cloneFlamelet(flamelets[curFlameletIndexFuel2-1]);
                        }
                    }
                }
            }

            if(!flameletSolved)
            {
                flamelets[nf]().updateTemperatureField();
            }

        }
        else
        {
                flamelets[nf]().updateTemperatureField();
        }


    }

    {
        if(curFlameletIndex > 0)
        {
            Info << "Computing flamelet to flamelet interactions" << endl;
            interaction->computeInteraction(turbulence->k()(), turbulence->epsilon()(), mu, flameletInjectorAddressing);
            Info << "Computing flamelet to flamelet interactions END" << endl;
        }
    }

