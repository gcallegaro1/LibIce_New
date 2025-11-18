// Calculate XiEqStar according to the selected equilibrium flame wrinkling model and to the flame regime
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    if (XiEqStarModel == "HerwegMaly")
    {
        XiEqStar = scalar(1.001) + XiCoef * pow(up/(up+SuLimit), 1.0/2.0) * pow(up/SuLimit, 5.0/6.0);

    }
    else if (XiEqStarModel == "Peters")
    {

        scalar a4 = 0.78;
        scalar b3 = 1.0;
        scalar b1 = b1Peters;

        scalar a4b32 = (a4*sqr(b3));
        volScalarField llfRatio = lTurb/deltaLTherm;
        volScalarField R = (a4b32)/(2.0*b1)*llfRatio;

        XiEqStar = scalar(1.001) - R + sqrt(sqr(R) + a4b32 * (llfRatio) * (up/(SuLimit)) );

        Info << "Peters, XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;

//        XiEqStar = scalar(1.001) - 0.5*0.39*llfRatio + sqrt( sqr(0.5*0.39*llfRatio) + 0.78 * (llfRatio) * (up/(SuLimit) ) ;

//        XiEqStar = scalar(1.001) + XiCoef * pow(up/(up+SuLimit), 1.0/2.0) * pow(up/SuLimit, 5.0/6.0);

    }
    else if (XiEqStarModel == "Gulder")
    {
        scalar ReLmax = 3200;

        XiEqStar = scalar(1.001) + XiCoef * sqrt(up/(SuLimit + SuMin))*Reta;

    }
    else
    {
        FatalError
            << args.executable() << " : Unknown XiEqStarModel model " << XiEqStarModel
            << abort(FatalError);
    }

    // XiEqStar weighted on the basis of Z?

    //XiEqStar *= pow(Lewis, LeExp);