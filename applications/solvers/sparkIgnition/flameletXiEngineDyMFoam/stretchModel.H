    if(stretchModel)
    {
        scalar flameRadius = monoDimFlameKernels[0]().flameRadius();
        scalar drdt = monoDimFlameKernels[0]().drdt();
        
        if (stretchModelType == "HerwegMaly")
        {

            //- Flame thickness calibrated to match the one used by Herweg and Maly
            //  in their stretch formulation. No info on flame thickness estimation
            //  performed by Herweg and Maly.
/*
            scalar flameThicknessHM = flameThickness/10.0;

            scalar A = ::pow(flameThicknessHM/(15.0 * lTurbForIgnition[0]), 0.5) * ::pow(::sqrt(2.0/3.0*kForIgnition[0])/SuForIgnition[0], 1.5);
            scalar C = 1.0/Le + ((Le-1.0)/Le) * Tact/(2.0 * TbForIgnition[0]);

            scalar H = wrinklingFactor*(XiEqStarIgnition[0] - 1.0)*C;
            scalar G = 1.0 + (2.0 * flameThicknessHM/(flameRadius+SMALL) * rhouForIgnition[0]/rhobForIgnition[0] * C);

            stretch.value() = (-1.0*H + ::pow((::pow(H, 2.0) - G*(A*C-1.0)), 0.5)) / G;

            Info    << "Stretch = " << stretch.value()
                    << ", thickness = " << flameThickness
                    << ", Herweg Maly flame thickness = " << flameThicknessHM
                    << ", A = " << A
                    << ", C = " << C
                    << ", H = " << H
                    << ", G = " << G
                    << endl;

*/
            {
                /*
                scalar flameThicknessHM = flameThickness/10.0;

                scalar A =
                            ::pow
                            (
                                flameThicknessHM
                                /
                                (15.0 * lTurbForIgnition[0])
                                ,
                                0.5
                            )
                            *
                            ::pow
                            (
                                ::sqrt(2.0/3.0*kForIgnition[0])
                                /SuForIgnition[0]
                                ,
                                1.5
                            );

                scalar B = 2.0 * flameThicknessHM/SuForIgnition[0] * drdt/flameRadius;

                stretch.value() = 1 - A - B;

                Info    << "Stretch = " << stretch.value()
                        << ", A = " << A
                        << ", B = " << B
                        << ", thickness = " << flameThickness
                        << ", Herweg Maly flame thickness = " << flameThicknessHM << endl;
                */

                //stretch.value() = 1.0 / (1.0 + 2.0 * 12. * chamberVolumeAverage(deltaLTherm, mesh, cylCells) / flameRadius);

                //stretch.value() = 1.0 - 12. * chamberVolumeAverage(deltaLTherm, mesh, cylCells) / sqr(flameRadius);
                //stretch.value() = max(stretch.value(), 0.01);

                
                scalar Markstein = 12.0;
                scalar num = Markstein * chamberVolumeAverage(deltaLTherm, mesh, cylCells) * drdt/flameRadius;
                scalar den = SuForIgnition[0];

                stretch.value() = 1.0 - num/den;

                Info    << "Stretch = " << stretch.value() << endl;
                Info << "num = " << num << ", den = " << den << endl;
                stretch.value() = max(0.001, stretch.value());

            }


        }
        else if (stretchModelType == "BradleyLau")
        {
            Info << "Bradley Lau stretch model" << endl;

            //-Coefficients updated from a more correct computation of the fitting function
            scalar A = 45.17;
            scalar B = 23000;
            scalar C = 18750;
            scalar D = 1632;
            scalar E = 48810;

            scalar ReLIgnStr = ::sqrt(2.0/3.0*kForIgnition[0]) * lTurbForIgnition[0] / (muuForIgnition[0]/rhouForIgnition[0]);

            scalar curvature = 1.0 / flameRadius;

            //* * Karlovitz stretch factor calculation * *//

            scalar KaBL = 0.157 * ::pow(::sqrt(2.0/3.0*kForIgnition[0])/SuForIgnition[0], 2.0) / ::pow(ReLIgnStr+SMALL, 0.5);

            //* * Zeldovich number calculation * *//

            scalar ZeBL = Tact * (TbForIgnition[0] - TuForIgnition[0]) / (::pow(TbForIgnition[0], 2.0) + SMALL);    // Zeldovich number, remembering that Tact = Eact / RRgas

            //* * Markstein number calculation * *//

            scalar gammaBL = (rhouForIgnition[0] - rhobForIgnition[0]) / rhouForIgnition[0];
            scalar intBoundary = gammaBL/((1.0 - gammaBL) + SMALL);
            scalar integralInMa = (A * ::pow(intBoundary, 2.0) + B * intBoundary + C) / ((::pow(intBoundary, 2.0) + D * intBoundary + E) + SMALL);

            scalar logIntBoundary = ::log(1.0/((1.0 - gammaBL) + SMALL));

            //- Markstein number evaluated on the UNBURNED side of the flame
            scalar MaBL = (1.0/(gammaBL+SMALL))*logIntBoundary + 0.5*ZeBL*(Le-1.0)*(1.0-gammaBL)/(gammaBL+SMALL)*integralInMa;


/*
            //- Markstein number evaluated on the BURNT side of the flame
            scalar MaBL =
            (
                (1.0/(gammaBL+SMALL))*logIntBoundary
                +
                    0.5*ZeBL*(Le-1.0)*(1.0-gammaBL)
                    /
                    (gammaBL+SMALL)*integralInMa
            )
            -
            logIntBoundary;
*/
            stretch.value() = (1.0 - KaBL*MaBL)/(1.0 + 2.0 * curvature * flameThickness * MaBL); // ok for spherical kernels

            stretch.value() = max(0.0, stretch.value());
            stretch.value() = min(1.0, stretch.value());

            Info    << "Stretch = " << stretch.value()
                    << ", thickness = " << flameThickness
                    << ", KaBL = " << KaBL
                    << ", MaBL = " << MaBL
                    << ", curvature = " << curvature
                    << endl;

            // 3D field
            {

                Info << "Bradley Lau stretch model in CFD domain" << endl;

                dimensionedScalar smallGrad("zero", dimensionSet(0, -1, 0, 0, 0, 0, 0), SMALL);
                volVectorField gradPV = fvc::grad(b);
                volVectorField dirNormalFlame = gradPV/(mag(gradPV)+smallGrad);
                volScalarField flameCurvature = mag(fvc::div(dirNormalFlame));
                const volScalarField& k = turbulence->k()();

                forAll(rho, celli)
                {

                    scalar ReLIgnStr = ::sqrt(2.0/3.0*k[celli]) * lTurb[celli] / (muu[celli]/rhou[celli]);

                    //* * Karlovitz stretch factor calculation * *//

                    scalar KaBL = 0.157 * ::pow(::sqrt(2.0/3.0*k[celli])/SuLimit[celli], 2.0) / ::pow(ReLIgnStr+SMALL, 0.5);

                    //* * Zeldovich number calculation * *//

                    scalar ZeBL = Tact * (Tb[celli] - Tu[celli]) / (::pow(Tb[celli], 2.0) + SMALL); // Zeldovich number, remembering that Tact = Eact / RRgas

                    //* * Markstein number calculation * *//

                    scalar gammaBL = (rhou[celli] - rhob[celli]) / rhou[celli];
                    scalar intBoundary = gammaBL/((1.0 - gammaBL) + SMALL);
                    scalar integralInMa = (A * ::pow(intBoundary, 2.0) + B * intBoundary + C) / ((::pow(intBoundary, 2.0) + D * intBoundary + E) + SMALL);

                    scalar logIntBoundary = ::log(1.0/((1.0 - gammaBL) + SMALL));

                    //- Markstein number evaluated on the UNBURNED side of the flame
                    scalar MaBL = (1.0/(gammaBL+SMALL))*logIntBoundary + 0.5*ZeBL*(Le-1.0)*(1.0-gammaBL)/(gammaBL+SMALL)*integralInMa;

/*
                    //- Markstein number evaluated on the BURNT side of the flame
                    scalar MaBL = ( (1.0/(gammaBL+SMALL))*logIntBoundary + 0.5*ZeBL*(Le-1.0)*(1.0-gammaBL)/(gammaBL+SMALL)*integralInMa )
                            -
                            logIntBoundary;
*/
                    /*
                    if(b[celli] < 0.99)
                    {
                        Info
                                << "KaBL = " << KaBL
                                << "MaBL = " << MaBL
                                << "flameCurvature[celli] = " << flameCurvature[celli]
                                << "deltaL0[celli] = " << deltaL0[celli]
                                << endl;
                    }
                    */
                    // stretchBLLCoeff to multiply KaBL*MaBL
                    I0[celli] = (1.0 - stretchBLLCoeff*KaBL*MaBL)/(1.0 + 2.0 * flameCurvature[celli] * deltaL0[celli] * MaBL); // ok for spherical kernels

                    I0[celli] = max(0.0, I0[celli]);
                    I0[celli] = min(1.0, I0[celli]);
                }

            }


        }
        else if(stretchModelType == "semiEmpirical")
        {
            stretch.value() = stretch0 + (1.0 - stretch0)*(1.0 - ::exp(-flameRadius/lStretch));
            Info << "semi-empirical stretch model, value = " << stretch.value() << endl;
        }
        else
        {
            FatalError
                << args.executable() << " : Unknown " << stretchModelType << " stretch model "
                << abort(FatalError);
        }
    }


    Info    << stretchModelType << ": Stretch = " << stretch.value() << endl;
