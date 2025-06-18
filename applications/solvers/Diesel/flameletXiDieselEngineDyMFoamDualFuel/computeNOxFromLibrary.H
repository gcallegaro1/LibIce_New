{

    /*volScalarField TuForNOx("TuForNOx", Tu);

    if(runTime.outputTime())
    {
        TuForNOx.write();
    }

    Info << "Tu for NOx, max = " << max(TuForNOx).value() << ", Tu for NOx, min = " << min(TuForNOx).value() << endl;
    */

    maxNOx = NOxLib->NOxMax
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        Tu,
        p,
        ShSource
    );

    volScalarField normalizedNOx("normalizedNOx", NOx/(maxNOx+SMALL));


    volScalarField NOxRRFromC =
    (
        NOxLib->NOxSourceFromC
        (
            runTime.deltaTValue(),
            Z,
            segZ2,
            normalizedC,
            segC2,
            Chi,
//            TuForNOx,
            Tu,
            p,
            rho,
            normalizedNOx,
            Y,
            h,
            ShSource
        )
    );


    volScalarField normalizedNOxMix("normalizedNOx", NOxMix/(maxNOx+SMALL));

    volScalarField NOxMixRRFromC = NOxLib->NOxSourceFromC
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
//        TuForNOx,
        Tu,
        p,
        rho,
        normalizedNOxMix,
        Y,
        h,
        ShSource
    );

    volScalarField NOxRRFromNOx =
    (
        NOxLib->NOxSourceFromNOx
        (
            runTime.deltaTValue(),
            Z,
            segZ2,
            normalizedNOx,
            segC2,
            Chi,
//            TuForNOx,
            Tu,
            p,
            rho,
            Y,
            h,
            ShSource
        )
    );

    volScalarField RRNOxLib("RRNOxLib", 0.0*NOxRRFromC);

    forAll(NOx, celli)
    {


        RRNOxLib[celli] = 0.0;


        if(normalizedC[celli] > .99)
        {
            RRNOxLib[celli] = NOxRRFromNOx[celli];
        }
        else
        {
            RRNOxLib[celli] = NOxRRFromC[celli];
        }

        if(normalizedNOx[celli] > .99)
        {
            RRNOxLib[celli] = 0.0;
        }

        if(NOx[celli] > maxNOx[celli])
        {
            RRNOxLib[celli] = 0.0;
        }

        if(Z[celli] > flamelets().ZMaxForLibrary())
        {
            RRNOxLib[celli] = 0.0;
        }

        if(Z[celli] < flamelets().ZMinForLibrary())
        {
            RRNOxLib[celli] = 0.0;
        }

    }

    volScalarField RRNOxMix("RRNOxLib", 0.0*RRNOPollutant);

    forAll(RRNOxMix, celli)
    {
        if(normalizedC[celli] < .9)
        {
            RRNOxMix[celli] = max(0, NOxMixRRFromC[celli]);
        }
        else
        {
            RRNOxMix[celli] =  RRNOPollutantMix[celli];
        }
    }

    solve
    (
        fvm::ddt(rho, NOx)
      + fvm::div(phi, NOx)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), NOx)
      ==
        RRNOxLib
      + RRNOPollutantLibDestr
      ,
        "c"
    );

    solve
    (
        fvm::ddt(rho, NOxMix)
      + fvm::div(phi, NOxMix)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), NOxMix)
      ==
        RRNOxMix,
        "c"
    );



/*
    forAll(NOx, celli)
    {
        if(Z[celli] > NOxLib->ZMaxForNOx())
        {
            NOx[celli] = min(NOx[celli], maxNOx[celli]);
        }
    }
*/
    forAll(normalizedNOx, celli)
    {
        normalizedNOx[celli] = min(1.0, NOx[celli]/(maxNOx[celli]+SMALL));
/*
        NOx[celli] = normalizedNOx[celli]*maxNOx[celli];

        if(Z[celli] > flamelets->ZMaxForLibrary())
        {
            NOx[celli] = 0.0;
        }

        if(Z[celli] < flamelets->ZMinForLibrary())
        {
            NOx[celli] = 0.0;
        }
*/

    }

    if(runTime.outputTime())
    {
        RRNOxLib.write();
        normalizedNOx.write();
        NOxRRFromNOx.write();
        NOxRRFromC.write();
    }

    //NOx.max(0.0);
    NOx.correctBoundaryConditions();
    globalThermNOxLib = fvc::domainIntegrate(rho*RRNOxLib).value();

}


