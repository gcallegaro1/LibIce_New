{

    volScalarField TuForNOx("TuForNOx", Tu);

    if(!flamelets.assumeMixingLine())
    {
        forAll(Tu, celli)
        {

            gasHThermoPhysics uMixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }

            forAll(Yunb, ns)
            {
                uMixture += Yunb[ns]*gasProperties[ns];
            }

            scalar curh = max(uMixture.Ha(p[celli], 300.), h[celli]);

            TuForNOx[celli] = uMixture.THa(curh, p[celli], T[celli]);

        }
    }
    else
    {

        labelList fuelIndexes(flamelets.fuelIndexes());

        PtrList<volScalarField> Yunburned(Y.size());
        PtrList<volScalarField> YunburnedOutput(Youtput.size());

        forAll(Yunburned, ni)
        {
            Yunburned.set
            (
                ni,
                new volScalarField("Yunb"+Y[ni].name(), Y[ni])
            );
        }

        forAll(YunburnedOutput, ni)
        {
            YunburnedOutput.set
            (
                ni,
                new volScalarField("Yunb"+Youtput[ni].name(), Youtput[ni])
            );
        }


        flamelets.updateComposition
        (
            ZFuel1,
            ZFuel2,
            ZFuel3,
            Yunburned,
            YunburnedOutput,
            Z,
            segZ2,
            .0*normalizedC,
            segC2,
            Chi,
            Tu,
            p
        );

        forAll(Tu, celli)
        {

            gasHThermoPhysics uMixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Yunburned[kk][celli];
            }

            forAll(Yunb, ns)
            {
                uMixture += Yunb[ns]*gasProperties[ns];
            }

            scalar hAtCurZ = h[celli];

            gasHThermoPhysics fuelMixture = gasProperties[fuelIndexes[0]];
            scalar hFuel = fuelMixture.Ha(p[celli], flamelets.TFuel1MixingLine());
            scalar hMinFuel = fuelMixture.Ha(p[celli], 310.0);

            if(flamelets.includeFuelEvaporation())
            {
                hFuel -= fuelHl;
                hFuel = max(hFuel, hMinFuel);
            }

            scalar hAir = (hAtCurZ - Z[celli] * hFuel)/(1.0 - Z[celli]);

            gasHThermoPhysics airMixture = 0.0 * gasProperties[0];

            scalarField Yair(Y.size());
            forAll(Yunb, kk)
            {
                Yair[kk] = Ytracers[kk][celli];
            }

            forAll(Yunb, ns)
            {
                airMixture += Yair[ns]*gasProperties[ns];
            }

            hAir = max(hAir, airMixture.Ha(p[celli], 300.0));

            TuForNOx[celli] = airMixture.THa(hAir, p[celli], Tu[celli]);

        }

    }

    if(runTime.outputTime())
    {
        TuForNOx.write();
    }

    Info << "Tu for NOx, max = " << max(TuForNOx).value() << ", Tu for NOx, min = " << min(TuForNOx).value() << endl;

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
            normalizedCForRR,
            segC2,
            Chi,
            TuForNOx,
//            Tu,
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
        normalizedCForRR,
        segC2,
        Chi,
        TuForNOx,
//        Tu,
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
            TuForNOx,
//            Tu,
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

        if(Z[celli] > flamelets.ZMaxForLibrary())
        {
            RRNOxLib[celli] = 0.0;
        }

        if(Z[celli] < flamelets.ZMinForLibrary())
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


