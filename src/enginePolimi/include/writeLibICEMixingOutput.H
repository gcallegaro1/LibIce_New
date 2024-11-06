
#ifndef _nonReacting
if(!firstTimeStep)
#endif
{   
    scalar cylMass = fvc::domainIntegrate(rho).value();

    #ifdef _withSpray
        scalar totUKin = fvc::domainIntegrate(rho*magSqr(U)).value()/2.0;
        
        if(Pstream::master() || !Pstream::parRun())
        {
            kUEnergyOut << runTime.timeName() << "\t" << totUKin/cylMass << "\t" << totUKin*nSectors << endl;
        }



        scalar zTreshold = 1e-3;

        scalar airInzThreshold = 0;
        scalar fuelInzThreshold = 0;
        
        #ifdef _tracers
        scalarField airInZThresholdNozzle(Ztracers.size(), 0);
        #endif
        
        forAll(rho, celli)
        {
            if(Z[celli] > zTreshold)
            {
                airInzThreshold += rho[celli]*mesh.V()[celli]*(1-Z[celli]);
                fuelInzThreshold += rho[celli]*mesh.V()[celli]*Z[celli];
               
                #ifdef _tracers

                forAll(Ztracers, zi)
                {
                    airInZThresholdNozzle[zi] += rho[celli]*mesh.V()[celli]*(1-Z[celli])*Ztracers[zi][celli]/Z[celli];
                }            

                #endif

            }
        }

        reduce(airInzThreshold, sumOp<scalar>());
        reduce(fuelInzThreshold, sumOp<scalar>());

        #ifdef _tracers
        reduce(airInZThresholdNozzle, sumOp<scalarField>());
        #endif
        
    #endif
    
    scalar totFuel = fvc::domainIntegrate(rho*Z).value();
    scalar totAir = fvc::domainIntegrate(rho*(1.0-Z)).value();
    
    #ifdef _withSpray
        if(Pstream::master() || !Pstream::parRun())
        {
            airMassEntrainedOut  <<  runTime.timeName() << "\t" << airInzThreshold << "\t" <<  fuelInzThreshold << "\t" << totFuel << "\t" << totAir << endl;
            //airMassEntrainedOutput  <<  runTime.timeName() << "\t" << airInzThreshold << "\t" <<  fuelInzThreshold << "\t" << totFuel << "\t" << totAir << endl;
        }
                        
        scalar Uinj = parcels.injectors()[0].velocity(runTime.value()) ; //it.velocity(runTime.value());
        //scalar Uinj = it.velocity(runTime.value());

        scalar afGlobal = 0;
        if(totFuel > SMALL)
        {
            afGlobal = totAir/totFuel;
        }
        scalar afEntrained = 0;
        if(fuelInzThreshold > SMALL)
        {
            afEntrained = airInzThreshold/fuelInzThreshold;
        }


        scalarField equivValuesForPollutants(15);
        scalarField massInEquivValues(15, 0);
        scalarField tempInEquivValues(15, 0);
        scalarField fuelMassInEquivValues(15, 0);

        PtrList<scalarField> YinEquivValues(15);
        forAll(YinEquivValues, gi)
        {
            YinEquivValues.set
            (
                gi,
                new scalarField(Y.size(), 0)
            );
        }


        scalarField hInEquivValues(15, 0);

        equivValuesForPollutants[0] = 0.3; // 2
        equivValuesForPollutants[1] = 0.4; // 3
        equivValuesForPollutants[2] = 0.5; // 4
        equivValuesForPollutants[3] = 0.6; // 5
        equivValuesForPollutants[4] = 0.7; // 6
        equivValuesForPollutants[5] = 0.8; // 7
        equivValuesForPollutants[6] = 0.9; // 8
        equivValuesForPollutants[7] = 1.0; // 9
        equivValuesForPollutants[8] = 1.1; // 10
        equivValuesForPollutants[9] = 1.2; // 11
        equivValuesForPollutants[10] = 1.5; // 12
        equivValuesForPollutants[11] = 2.0; // 13
        equivValuesForPollutants[12] = 2.5; // 14
        equivValuesForPollutants[13] = 3; // 15
        equivValuesForPollutants[14] = 4; // 16

    //    volScalarField equivRatio = (1.0-1.0/flamelets->stoichiometricMixtureFraction())/(1.0-1.0/(Z+SMALL));

        volScalarField equivRatio = (1.0/stoichiometricMixtureFraction- 1.0)/
                                    max(SMALL,(1.0/(Z+SMALL) - 1.0));

        scalar maxEqvr = max(equivRatio).value();
        scalar minEqvr = min(equivRatio).value();
        
        Info << "equiv max = " << maxEqvr << ", equiv min = " << minEqvr << ", stoich Z = " << stoichiometricMixtureFraction << endl;

        #ifdef _nonReacting
        volScalarField& he = thermo.he();
        #endif
        
        forAll(equivRatio, celli)
        {
            if(equivRatio[celli] <  equivValuesForPollutants[0] + 0.5 * (equivValuesForPollutants[1] - equivValuesForPollutants[0] ))
            {
                massInEquivValues[0] += rho[celli]*mesh.V()[celli];
                fuelMassInEquivValues[0] += rho[celli]*Z[celli]*mesh.V()[celli];
                #ifdef _nonReacting
                hInEquivValues[0] += rho[celli]*mesh.V()[celli]*he[celli];
                #else 
                hInEquivValues[0] += rho[celli]*mesh.V()[celli]*h[celli];
                #endif
                forAll(Y, ns)
                {
                    YinEquivValues[0][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
                }
            }

            for(label equivi = 1; equivi < equivValuesForPollutants.size()-1; equivi++)
            {
                if
                (
                    equivRatio[celli] >= equivValuesForPollutants[equivi] - 0.5 * (equivValuesForPollutants[equivi] - equivValuesForPollutants[equivi-1])
                    &&
                    equivRatio[celli] <  equivValuesForPollutants[equivi] + 0.5 * (equivValuesForPollutants[equivi+1] - equivValuesForPollutants[equivi])
                )
                {
                    massInEquivValues[equivi] += rho[celli]*mesh.V()[celli];
                    fuelMassInEquivValues[equivi] += rho[celli]*Z[celli]*mesh.V()[celli];
                    #ifdef _nonReacting
                    hInEquivValues[equivi] += rho[celli]*mesh.V()[celli]*he[celli];
                    #else                
                    hInEquivValues[equivi] += rho[celli]*mesh.V()[celli]*h[celli];
                    #endif
                    forAll(Y, ns)
                    {
                        YinEquivValues[equivi][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
                    }
                }
            }

            if(equivRatio[celli] >= equivValuesForPollutants[13] + 0.5 * (equivValuesForPollutants[14] - equivValuesForPollutants[13]))
            {
                massInEquivValues[14] += rho[celli]*mesh.V()[celli];
                fuelMassInEquivValues[14] += rho[celli]*Z[celli]*mesh.V()[celli];
                #ifdef _nonReacting
                hInEquivValues[14] += rho[celli]*mesh.V()[celli]*he[celli];
                #else
                hInEquivValues[14] += rho[celli]*mesh.V()[celli]*h[celli];
                #endif
                forAll(Y, ns)
                {
                    YinEquivValues[14][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
                }
            }

        }

        reduce(massInEquivValues, sumOp<scalarField>());
        reduce(fuelMassInEquivValues, sumOp<scalarField>());
        forAll(YinEquivValues, gi)
        {
            reduce(YinEquivValues[gi], sumOp<scalarField>());
            YinEquivValues[gi] /= (massInEquivValues[gi]+SMALL);
        }
        reduce(hInEquivValues, sumOp<scalarField>());

        forAll(massInEquivValues, gi)
        {

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(YinEquivValues[gi], ns)
            {
                mixture += YinEquivValues[gi][ns]/gasProperties[ns].W() * gasProperties[ns];
            }

            if(massInEquivValues[gi] > 1e-10)
            {
                #ifdef _nonReacting
                tempInEquivValues[gi] = mixture.THE(hInEquivValues[gi]/massInEquivValues[gi], 1e5, 1000.0);
                #else
                tempInEquivValues[gi] = mixture.THa(hInEquivValues[gi]/massInEquivValues[gi], 1e5, 1000.0);
                #endif
            }
            else
            {
                tempInEquivValues[gi] = 0.0;
            }

        }

        if(Pstream::master() || !Pstream::parRun())
        {

            massInEquivValuesOut << runTime.timeName() << "\t";
            tempInEquivValuesOut << runTime.timeName() << "\t";
            massFracInEquivValuesOut << runTime.timeName() << "\t";
            fuelMassInEquivValuesOut << runTime.timeName() << "\t";

            forAll(massInEquivValues, gi)
            {
                massInEquivValuesOut << massInEquivValues[gi]*nSectors << "\t";
                tempInEquivValuesOut << tempInEquivValues[gi] << "\t";
                massFracInEquivValuesOut << massInEquivValues[gi]/sum(massInEquivValues) << "\t";
                fuelMassInEquivValuesOut << fuelMassInEquivValues[gi] << "\t";
            }

            massInEquivValuesOut << endl;
            fuelMassInEquivValuesOut << endl;
            tempInEquivValuesOut << endl;
            massFracInEquivValuesOut << endl;

        }
    #endif



    scalar meanYFuel = totFuel / cylMass;
    scalar avgAfRatio = totAir / (totFuel + SMALL);

    scalar YfuelVar = 0.0;

    forAll(rho, celli)
    {
        YfuelVar += ::sqr(meanYFuel - Z[celli]);
    }

    reduce(YfuelVar, sumOp<scalar>());

    scalar rhoSize = rho.size();
    reduce(rhoSize, sumOp<scalar>());

    scalar sigmaih = ::sqrt(avgAfRatio)/ (1.0 + avgAfRatio);
    scalar sigma = ::sqrt(YfuelVar/rhoSize);

    scalar ih = 1.0 - sigma/(sigmaih+SMALL);
    
    
    
    scalar kMassAveraged = fvc::domainIntegrate(rho*turbulence->k()).value()/cylMass;
    scalar uPrimeFromKMassAveraged = ::sqrt(2.0/3.0*kMassAveraged);
    
    

    if(Pstream::master() || !Pstream::parRun())
    {
        homogOut << runTime.timeName() << "\t" << ih << endl;

        #ifdef _withSpray
            mixingSummary   << runTime.timeName() << "\t"               // 1
                            << Uinj << "\t"                             // 2
                            << uPrimeFromKMassAveraged << "\t"          // 3
                            << totUKin/cylMass << "\t"                  // 4
                            << kMassAveraged << "\t"                    // 5
                            #ifndef _nonReacting
                            << rohrRif*nSectors << "\t"                 // 6
                            #else 
                            << 0*nSectors << "\t"                 // 6
                            #endif
                            << airInzThreshold << "\t"                  // 7
                            << fuelInzThreshold << "\t"                 // 8
                            << totFuel << "\t"                          // 9
                            << totAir << "\t"                           // 10
                            << afGlobal << "\t"                         // 11
                            << afEntrained << "\t"                      // 12
                            << ih << endl;                              // 13
        #endif

        #ifdef _withSpray
        #ifdef _tracers
        forAll(mixingSummaryNozzle, kk)
        {
            *mixingSummaryNozzle[kk] <<   runTime.timeName() << "\t" <<   airInZThresholdNozzle[kk] << endl;
        }
        #endif
        #endif

    }

}

#ifdef _withSpray
    {
        scalar totFuelMassFlowRate = 0;

        forAll(parcels.injectors(), kk)
        {
            scalar massFlowRate = parcels.injectors()[kk].curMfr(runTime.value());
            totFuelMassFlowRate += massFlowRate;
        }

        totFuelMassFlowRate *= nSectors;


        if(Pstream::master() || !Pstream::parRun())
        {
            injRateOut << runTime.timeName() << "\t" << totFuelMassFlowRate << endl;
        }
    }
#endif
