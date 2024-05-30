    scalar ReLForIgnition = ::sqrt(2.0/3.0*kForIgnition[0]) * lTurbForIgnition[0] / (muuForIgnition[0]/rhouForIgnition[0]);
    scalar EtaForIgnition = ::pow(::pow(muuForIgnition[0]/rhouForIgnition[0],3.0)/epsForIgnition[0],0.25);

    scalar lengthRatioForIgnition = EtaForIgnition/flameThickness;
    
    if(verbose)
    {
        Info << "ReLForIgnition = " << ReLForIgnition << endl;
        Info << "EtaForIgnition = " << EtaForIgnition << endl;
        Info << "lengthRatioForIgnition = " << lengthRatioForIgnition << endl;
    }
    
    volScalarField lTurbReL = ::pow(0.09, 0.75) * pow(turbulence->k(), 1.5)/(turbulence->epsilon());
    //Info << "lTurbReL" << endl;

    etaDelta = Eta/(unstrainedLaminarFlameSpeed->deltaL()+dimensionedScalar("small",dimLength, SMALL));
    ReL = sqrt(2.0/3.0*turbulence->k()) * lTurbReL / (muu/rhou);

    Karlovitz = sqrt(turbulence->epsilon()/(muu/rhou))/((SuLimit + SuMin)/(deltaLTherm+dimensionedScalar("small",dimLength, SMALL)));

    //Karlovitz = 0.145 * pow(up/(SuLimit + SuMin),2.0) * pow(ReL, -0.5);
    KarlovitzBray = 0.145 * pow(up/(SuLimit + SuMin),2.0) * pow(ReL, -0.5);
    
    if(verbose)
    {
        Info << "Karlovitz: max = " << max(Karlovitz).value() << ", min = " << min(Karlovitz).value() << endl;
        Info << "KarlovitzBray: max = " << max(KarlovitzBray).value() << ", min = " << min(KarlovitzBray).value() << endl;
    }
    
    I0Bray = AI0Bray * Tu / Tb * pow(KarlovitzBray, BI0Bray);
    forAll(I0Bray, celli)
    {
        I0Bray[celli] = min(1.0, I0Bray[celli]);
    }

    Damkohler = (SuLimit + SuMin)/up * lTurb/deltaLTherm;

    // Calculate XiEqStar according to the selected equilibrium flame wrinkling model and to the flame regime
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    if (XiEqStarModel == "HerwegMaly")
    {
        XiEqStar = scalar(1.001) + XiCoef * pow(up/(up+(SuLimit + SuMin)), 1.0/2.0) * pow(up/(SuLimit + SuMin), 5.0/6.0);

    }
    else if (XiEqStarModel == "Peters")
    {

        scalar a4 = a4Peters;
        scalar b3 = b3Peters;
        scalar b1 = b1Peters;

        scalar a4b32 = (a4*sqr(b3));

        volScalarField deltaLFlame = deltaLTherm;

        if(!useDiffusiveFlameThickness)
        {
            deltaLFlame = unstrainedLaminarFlameSpeed->deltaL();
        }

        Damkohler = (SuLimit + SuMin)/up * lTurb/deltaLFlame;

        volScalarField llfRatio = lTurb/deltaLFlame;


        volScalarField R = (a4b32)/(2.0*b1)*llfRatio;

        XiEqStar = scalar(1.001) - R + sqrt(sqr(R) + a4b32 * (llfRatio) * (up/(SuLimit + SuMin)) );

        Info << "Peters, XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;


    }
    else if (XiEqStarModel == "Gulder")
    {
        scalar ReLmax = 3200;

        if
        (                               //- Wrinkled regime
            lengthRatioForIgnition >= 1.5
            &&
            ReLForIgnition < ReLmax
        )
        {
            if(verbose)
            {
                Info << "--> Wrinkled flame regime" << endl;
            }
            
            // based on Kolmogorov Scale

          XiEqStar = scalar(1.001) + XiCoef * sqrt(up/(SuLimit + SuMin))*Reta;
//            XiEqStar = scalar(1.001) + XiW1Coef * exp(XiW2Coef * sqrt(up/(SuLimit + SuMin))) * pow(ReL,0.25);

        }
        else
/*
        else if
        (                       //- Thickened-Wrinkled regime
            lengthRatioForIgnition >= 0.6
            &&
            ReLForIgnition < ReLmax
        )
*/
        {
            if(verbose)
            {
                Info << "--> Thickened-Wrinkled flame regime" << endl;
            }
            // based on Integral length Scale

//          XiEqStar = scalar(1.001) + XiCoef * sqrt(up/(SuLimit + SuMin))*Reta;
//            XiEqStar = scalar(1.001) + XiW1Coef * exp(XiW2Coef * sqrt(up/(SuLimit + SuMin))) * pow(ReL,0.25);
            XiEqStar = scalar(1.001) + XiCoef * sqrt(up/(SuLimit + SuMin))*Reta;

        }
/*
        else                            //- Possible distributed rection regime
        {
            XiEqStar = 6.4*pow(up/(SuLimit+SuMin), 0.25);

            FatalError
                << args.executable() << " : possible Distributed Reaction Regime!"
                << abort(FatalError);
        }
*/
    }
    else if (XiEqStarModel == "GulderDifferentRegimes")
    {

        lTurb = ::pow(0.09, 0.75) * pow(turbulence->k(), 1.5)/(turbulence->epsilon());
        ReL = sqrt(2.0/3.0*turbulence->k()) * lTurb / (muu/rhou);
        Eta = pow(pow(muu/rhou,3.0)/(turbulence->epsilon()),0.25);

        deltaL0 = (muu/rhou)/(SuLimit + SuMin);   // consistent with Gulder
        deltaLTherm = (kappau/Cpu/rhou)/(SuLimit + SuMin);

        lengthRatio = Eta/deltaL0;

        scalar ReLmax = 3200;

        forAll(lengthRatio, cellI)
        {
            if
            (
                //- Wrinkled regime
                lengthRatio[cellI] >= 1.5
                &&
                ReL[cellI] < ReLmax
            )
            {
                flameRegime[cellI] = 0;
                XiEqStar[cellI] = scalar(1.001) + XiCoef * std::sqrt(up[cellI]/(SuLimit[cellI] + SuMin.value()))*Reta[cellI];
            }
            else if
            (
                //- Thickened-Wrinkled regime
                lengthRatio[cellI] >= 0.6
                &&
                ReL[cellI] < ReLmax
            )
            {
                flameRegime[cellI] = 1;
                XiEqStar[cellI] = scalar(1.001) + XiW1Coef * std::exp(XiW2Coef * std::sqrt(up[cellI]/(SuLimit[cellI] + SuMin.value()))) * std::pow(ReL[cellI],0.25);
            }
            else
            {
                //- Possible distributed rection regime
                flameRegime[cellI] = 2;
                XiEqStar[cellI] = 6.4*std::pow(up[cellI]/(SuLimit[cellI]+SuMin.value()), 0.25);
            }
        }
    }
    else
    {
        FatalError
            << args.executable() << " : Unknown XiEqStarModel model " << XiEqStarModel
            << abort(FatalError);
    }

//    Info << "No Lewis; XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;
//    Info << "No Lewis; St max = " << max(XiEqStar*SuLimit).value() << ", St min = " << min(XiEqStar*SuLimit).value() << endl;
    if(verbose)
    {
        Info << "Su0 max = " << max(SuLimit).value() << ", Su0  min = " << min(SuLimit).value() << endl;
    }
    XiEqStar *= pow(Lewis, LeExp);

    if(verbose)
    {
        Info << "XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;
        Info << "St max = " << max(XiEqStar*SuLimit).value() << ", St min = " << min(XiEqStar*SuLimit).value() << endl;
    }
    
    // Update XiEqStarIgnition

    forAll(volumesForLt, i)
    {
        scalar massInVolume = 0;
        scalar XiEqStarInVolume = 0;

        forAll(volumesForLt[i], j)
        {
            label curCell = volumesForLt[i][j];
            massInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell];
            XiEqStarInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*XiEqStar[curCell];
        }

        reduce(XiEqStarInVolume, sumOp<scalar>());
        reduce(massInVolume, sumOp<scalar>());

        XiEqStarIgnition[i] = XiEqStarInVolume/massInVolume;
    }
    
    if(verbose)
    {
        Info << "Updated XiEqStarIgnition = " << XiEqStarIgnition[0] << endl;
        Info << "XiEqStarIgnition[0] - 1.0  = " << XiEqStarIgnition[0] - 1.0 << endl;
    }
    
