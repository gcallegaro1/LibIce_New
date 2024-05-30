//- Algebraic laminar-turbulent flame transition proposed by Herweg and Maly

    const ignitionSite& ignSite = ign.sites()[0];

    scalar tfd = CSIgn*(runTime.value() - ignSite.time());

    //- Store the previous time-step wrinkling factor value to avoid a non-physical reduction of the laminar-to-turbulent transition process
    scalar wrinklingFactorOld = wrinklingFactor;
    
    wrinklingFactor = 0.0;

    if(tfd > SMALL)
    {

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


        scalar t1 =
                    ::pow
                    (
                        1.0 - ::exp
                        (
                            -(monoDimFlameKernels[0]().flameRadius())/(lTurbForIgnition[0])
                        )
                        ,
                        0.5
                    );

        scalar t2 =
                    ::pow
                    (
                        1.0 - ::exp
                        (
                            -(velForIgnition+SuForIgnition[0])/(lTurbForIgnition[0])*tfd
                        )
                        ,
                        0.5
                    );

        wrinklingFactor = t1*t2;

        //Info << "tfd = " << tfd << ", tTurbForIgnition[0] = " << tTurbForIgnition[0] << endl;
        //wrinklingFactor = ::sqrt(1-::exp(-(tfd+tDelay)/(CSIgn*tTurbForIgnition[0])));

        Info    << "Estimated wrinklingFactor = " << wrinklingFactor
                << ", tTurbForIgnition = " << CSIgn*tTurbForIgnition[0]
                << ", ratio = " <<  (tfd+tDelay)/(CSIgn*tTurbForIgnition[0])
                << ", tfd = " << tfd+tDelay << endl;

    }
    
    if(wrinklingFactor < wrinklingFactorOld)
    {   
        if(verbose)
        {
            Info    << "-->> Estimated wrinklingFactor LOWER than previous time-step wrinklingFactor!" << endl;
            Info    << "     Its value will be limited to previous time-step one. " << endl;
        }
                      
        wrinklingFactor = wrinklingFactorOld;
        
        if(verbose)
        {
            Info    << "     wrinklingFactor = " << wrinklingFactor << endl;
        }
        else
        {
            if(wrinklingFactor < .99)
            {
                Info    << "     wrinklingFactor = " << wrinklingFactor << endl;
            }
        }
    }


