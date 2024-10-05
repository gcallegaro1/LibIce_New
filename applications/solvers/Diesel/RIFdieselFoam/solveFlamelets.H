    boolList sprayCells(p.size(), false);

    /*
    forAllIter(PolimiCloud<parcel>, dieselSpray, pIter)
    {
        sprayCells[pIter().cell()] = true;
    }
    */

    scalarField fuelMass(nFlamelets, 0.0);

    forAll(fuelMass, kk)
    {
        fuelMass[kk] = fvc::domainIntegrate(Fi[kk]*rho).value();
    }

    forAll(activeFlamelets, kk)
    {
        activeFlamelets[kk] = flamelets[kk]().isActive(Fi[kk]);
    }

    forAll(activeFlamelets, kk)
    {
        reduce(activeFlamelets[kk], orOp<bool>());
    }

    scalar maxZ = max(Z.internalField()).value();
    reduce(maxZ, maxOp<scalar>());

    scalarField IfMaxZ(nFlamelets, 0);

    forAll(rho, celli)
    {
        for(label nf = 0; nf < nFlamelets; nf++)
        {
            if(activeFlamelets[nf] && If[nf][celli] > 1e-3)
            {
                if(IfMaxZ[nf] < Z[celli])
                {
                    IfMaxZ[nf] = Z[celli];
                }
            }
        }
    }

    reduce(IfMaxZ, maxOp<scalarField>());

    Info << "Z max is : " << maxZ << endl;
    for(label nf = 0; nf < nFlamelets; nf++)
    {
        Info << "Flamelet: " << nf << ", max Z is = " << IfMaxZ[nf] << endl;
    }

    if((fvc::domainIntegrate(rho*Z).value()) > minFuelVap)
    {
        sdr[0]().computeChiSt();
    }

    scalar totEvaporatedFuel = fvc::domainIntegrate(rho*Z).value();

    updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);

    for(label nf = 0; nf < nFlamelets; nf++)
    {

        if(activeFlamelets[nf] || clonedFlamelet[nf])
//        if(activeFlamelets[nf])
        {

            flameletAge[nf] += runTime.deltaTValue();

            sdr[nf]().computeFz();
//            sdr[nf]().computeChiSt();

            Info << "Computing stoichiometric scalar dissipation rate field for flamelet " << nf << endl;
            const volScalarField& chiStMean = sdr[nf]().ChiSt();
            Info << "Computing mean stoichiometric scalar dissipation rate for flamelet " << nf << endl;

            scalar oldChi = ChiStMean[nf];

            if(sprayCellsOnChiSt)
            {
                

                
                /*                
                if
                (
                    (freezeSDR && nf == curFlameletIndex) 
                    || 
                    !freezeSDR
                )
                */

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
                
                if(freezeSDR && nf != curFlameletIndex)
                {
                    scalar newChi =  ChiStMean[nf];
                    if(newChi > oldChi)
                    {
                         ChiStMean[nf] = oldChi;
                    }
                }
                
            }
            else
            {
                /*
                if
                (
                    (freezeSDR && nf == curFlameletIndex) 
                    || 
                    !freezeSDR
                )
                */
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

                if(freezeSDR && nf != curFlameletIndex)
                {
                    scalar newChi =  ChiStMean[nf];
                    if(newChi > oldChi)
                    {
                         ChiStMean[nf] = oldChi;
                    }
                }

            }
            
            if(runTime.value() < lastEOI)
            {
                lastChiStBeforeEOI[nf] = ChiStMean[nf];
            }

            if(runTime.value() >= lastEOI && freezeChiAtEOI)
            {
                ChiStMean[nf] = lastChiStBeforeEOI[nf];
            }
            if(ChiStMean[nf] > ChiMax)
            {
                ChiMax = ChiStMean[nf];
            }


            ChiStOutput[nf] = ChiStMean[nf];
            Info << "ChiStMean = " << ChiStMean[nf] << endl;

            Info << "Flamelet " << nf << ", fuel mass = " << fuelMass[nf] << ", minFuelVap = " << minFuelVap << endl;

            bool flameletSolved = false;

            Info << "totEvaporatedFuel = " << totEvaporatedFuel << ", minEvaporatedMass = " << minEvaporatedMass << endl;

            if(totEvaporatedFuel > minEvaporatedMass)
            {
                if(ChiMax > minChiForFlamelet)
                {

                    Info << "Chi = " << ChiMax << ", minChiForF = " << minChiForFlamelet << endl;

                    Info << "fuelMass[nf] = " << fuelMass[nf] << ", minFuelVapInFlamelet[nf] = " << minFuelVapInFlamelet[nf] << endl;

                    if(fuelMass[nf] > minFuelVapInFlamelet[nf]-SMALL)
                    {
                        Info << "Solving flamelet " << nf << ", ZMax = " << IfMaxZ[nf] << ", age is " << flameletAge[nf] << " s" << ", min age = " << minFlameletAge << endl;
                        flameletSolved = true;
                        flamelets[nf]().updateMixingFieldDistribution(ChiStMean[nf], IfMaxZ[nf]);
                        flamelets[nf]().evolveRegion();
                    }
                    else
                    {
                        // clone flamelet until it reaches the correct amount of mass
                        if(nf == curFlameletIndex && cloneFlamelet[curFlameletIndex])
                        {
                            Info << "cloning flamelet " << nf << " since its mass is still less than " << minFuelVapInFlamelet[nf] << " kg" << endl;
                            flamelets[curFlameletIndex]().cloneFlamelet(flamelets[curFlameletIndex-1]);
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
    
    #ifndef _dualFuelRIF
    {
        if(curFlameletIndex > 0)
        {
            Info << "Computing flamelet to flamelet interactions" << endl;
            interaction->computeInteraction(turbulence->k()(), turbulence->epsilon()(), mu, flameletInjectorAddressing);
            Info << "Computing flamelet to flamelet interactions END" << endl;
        }
    }
    #endif

