    //scalar tfd = runTime.value() - ignSite.time();

    scalar TayIgnition = ::sqrt(10.0*muuForIgnition[0]/rhouForIgnition[0]*kForIgnition[0]/epsForIgnition[0]);

    dimensionedScalar flameRadiusOld(flameRadius);
    
    //TO BE ADDED in the solver! ------->
    scalar deltaLThermMean = deltaLTherm.weightedAverage(mesh.V()).value();

    if(foundPrechamber)
    {
        deltaLThermMean = chamberVolumeAverage(deltaLTherm, mesh, "prechamberCells");    
    }
    //TO BE ADDED in the solver! <------

    scalar tauI0 = TbForIgnition[0]/TuForIgnition[0] - 1.0;

    scalar ReLIgn = uprimeForIgnition[0]*lTurbForIgnition[0]/(muuForIgnition[0]/rhouForIgnition[0]);
    scalar Ka = 0.145*::sqr(uprimeForIgnition[0]/SuForIgnition[0])/::sqrt(ReLIgn);

    scalar I0ForKernel = min(1.0, AI0Bray/(1.0+tauI0)*::pow(Ka, BI0Bray));


    if(!includeTurbulentStretch)
    {
        I0ForKernel = 1.0;
    }

    scalar I0HM =
    min
    (
        1.0,
        1.0
        -
        ::sqrt
        (
            deltaLThermMean/(15.0*lTurbForIgnition[0])
        )
        *
        ::pow
        (
            uprimeForIgnition[0]/SuForIgnition[0]
            ,
            1.5
        )
        - 2.0 * deltaLThermMean/flameRadius.value()*rhouForIgnition[0]/rhobForIgnition[0]
    );

    scalar I0Lam = 1.0 - Mac*deltaLThermMean/SuForIgnition[0]*2.0*dfrdt.value()/flameRadius.value();
    Info << "Markstein number: " << Mac << ", Markstein Length: " << Mac*deltaLThermMean*1000.0 << " mm" << endl;
    Info << "Integral length: " << lTurbForIgnition[0] << ", Taylor scale: " << CTay*TayIgnition << endl;
    Info << "I0ForKernel: " << I0ForKernel << ", tauI0: " << tauI0 << ", I0Lam = " << I0Lam << ", Ka: " << Ka << ", ReL = " << ReLIgn << endl;

    Info << "I0ForKernel: " << I0ForKernel << ", I0HM: " << I0HM << ", I0Lam = " << I0Lam << endl;

    label nSubCycles = 100;
    scalar dtRad = runTime.deltaTValue()/nSubCycles;

    if(flameRadius.value() > CTay*TayIgnition)
    {
        if(!setTIgnition)
        {
            setTIgnition = true;
            tIgnition = runTime.value() - ignSite.time();
        }
    }

    for(label i = 0; i < nSubCycles; i++)
    {
        scalar curT = runTime.value() - ignSite.time() + scalar(i+1)*dtRad;

        scalar olddfr = SMALL;

        //if(flameRadius.value() > 0.5*lTurbForIgnition[0])
        if(setTIgnition)
        {

            scalar laminarStretch = 1.0 - Mac*deltaLThermMean/SuForIgnition[0]*2.0*dfrdt.value()/flameRadius.value();

            scalar velForIgnition = ::sqrt
                                    (
                                        ::sqr
                                        (
                                            uprimeForIgnition[0]
                                        )
                                        +
                                        /*
                                        ::sqr
                                        (
                                            mag(UForIgnition[0])
                                        )
                                        */
                                        ::sqr(mag(flameKernelVelocity))
                                    );

            if(laminarStretch < I0ForKernel)
            {


//                scalar Adrk = ::pow(uprimeForIgnition[0]/(uprimeForIgnition[0] + SuForIgnition[0]), 0.5);
                scalar Adrk = ::pow(velForIgnition/(velForIgnition + SuForIgnition[0]), 0.5);

                scalar Bdrk = ::pow
                                (
                                    1.0 - ::exp
                                    (
                                        -(flameRadius.value()-CTay*TayIgnition)/(lTurbForIgnition[0])
                                    )
                                    ,
                                    0.5
                                );

                scalar Cdrk = ::pow
                                (
                                    1.0 - ::exp
                                    (
//                                        -(uprimeForIgnition[0]+SuForIgnition[0])/(lTurbForIgnition[0])*(curT-tIgnition)
                                        -(velForIgnition+SuForIgnition[0])/(lTurbForIgnition[0])*(curT-tIgnition)
                                    )
                                    ,
                                    0.5
                                );

                scalar Ddrk = 2.0*Mac*deltaLThermMean/(flameRadius.value()*SuForIgnition[0]);

                scalar Edrk = (rhobForIgnition[0]/rhouForIgnition[0])/SuForIgnition[0]+Ddrk;

                scalar Fdrk = 1.0 / Edrk;
                scalar Gdrk = 0;

                Gdrk = Adrk*Bdrk*Cdrk*(XiEqStarIgnition[0]-1)/Edrk;

                scalar AA = ::sqr(1.0/Gdrk);
                scalar BB = Ddrk - 2.0 * Fdrk/::sqr(Gdrk);
                scalar CC = ::sqr(Fdrk/Gdrk)-1;

                scalar DD = ::sqrt(::sqr(BB) - 4.0 * AA*CC);

                scalar sol1 = (-BB - DD)/(2.0*AA);
                scalar sol2 = (-BB + DD)/(2.0*AA);

                dfrdt.value() = max(0,max(sol1,sol2));

            }
            else
            {


                scalar Adrk = ::pow(velForIgnition/(velForIgnition + SuForIgnition[0]), 0.5);

                scalar Bdrk = ::pow
                                (
                                    1.0 - ::exp
                                    (
                                        -(flameRadius.value()-CTay*TayIgnition)/(lTurbForIgnition[0])
                                    )
                                    ,
                                    0.5
                                );

                scalar Cdrk = ::pow
                                (
                                    1.0 - ::exp
                                    (
                                        -(velForIgnition+SuForIgnition[0])/(lTurbForIgnition[0])*(curT-tIgnition)
                                    )
                                    ,
                                    0.5
                                );

               dfrdt.value() =  (I0ForKernel + ::sqrt(I0ForKernel)*Adrk*Bdrk*Cdrk*(XiEqStarIgnition[0]-1))*(rhouForIgnition[0]/rhobForIgnition[0])*SuForIgnition[0] ;
            }

        }
        else
        {
            scalar Adrk = rhouForIgnition[0]/rhobForIgnition[0];
            scalar Bdrk = SuForIgnition[0];
            scalar Cdrk = 1.0+2.0*Adrk*Mac*deltaLThermMean/(flameRadius.value());
            dfrdt.value() = Adrk*Bdrk/Cdrk;
        }

        flameRadius += dfrdt*dimensionedScalar("dtRad", dimTime, dtRad);

/*
        Info << "delta R = " << (flameRadius-flameRadiusOld).value()
            << ", u' = " << uprimeForIgnition[0]
            << ", Li = " << lTurbForIgnition[0]
            << ", dfrdt = " << dfrdt.value()
            << ", Sl0 = " << rhouForIgnition[0]/rhobForIgnition[0]*SuForIgnition[0]
            << ", Sl0 = " << SuForIgnition[0]
            << ", radius = " << flameRadius.value() << endl;
*/
    }



    Info    << "flameRadius = " << flameRadius
            << ", wrinklingFactor = " << wrinklingFactor
            << ", XiEqStarIgnition = " << XiEqStarIgnition[0]
            << ", XiEqIgnition = " << stretch.value() + wrinklingFactor*::pow(stretch.value(),0.5)*(XiEqStarIgnition[0] - 1.0) << endl;
