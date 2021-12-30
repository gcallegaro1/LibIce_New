    scalar dt = runTime.deltaTValue();

    volScalarField maxZ2 = Z * (1. - Z);

    forAll(maxZ2, celli)
    {
        maxZ2[celli] = max(maxZ2[celli], VSMALL);
    }

    Info << "max Z2" << endl;

    volScalarField maxC2 = normalizedC * (1. - normalizedC);

    forAll(maxC2, celli)
    {
        maxC2[celli] = max(maxC2[celli], VSMALL);
    }
    
    volScalarField::Boundary& maxC2Boundary = maxC2.boundaryFieldRef();
    volScalarField::Boundary& maxZ2Boundary = maxZ2.boundaryFieldRef();
    
    forAll(maxC2Boundary, patchi)
    {
        forAll(maxC2Boundary[patchi], facei)
        {
            maxC2Boundary[patchi][facei] = max(maxC2.boundaryField()[patchi][facei], VSMALL);
            maxZ2Boundary[patchi][facei] = max(maxZ2.boundaryField()[patchi][facei], VSMALL);
        }
    }

    Info << "max C2" << endl;
    segZ2 = Z2 / (maxZ2+SMALL);
    segC2 = c2 / (maxC2+VSMALL);
    Info << "computed segregation" << endl;


    forAll(segZ2, celli)
    {
        segZ2[celli] = max(0.0, min(segZ2[celli], 1.0));
        segC2[celli] = max(0.0, min(segC2[celli], 1.0));
    }
    
    volScalarField::Boundary& segZ2Boundary = segZ2.boundaryFieldRef();
    volScalarField::Boundary& segC2Boundary = segC2.boundaryFieldRef();
    
    forAll(segZ2.boundaryField(), patchi)
    {
        forAll(segZ2.boundaryField()[patchi], facei)
        {
            if(Z.boundaryField()[patchi][facei] < 1e-2)
            {
                segZ2Boundary[patchi][facei] = 0.0;
            }
            if(c.boundaryField()[patchi][facei] < 1e-2)
            {
                segC2Boundary[patchi][facei] = 0.0;
            }
        }
    }

    Info << "pre sz2" << endl;


    Pout << "pre sz2" << endl;

    Info << "sC2" << endl;

    Pout << "pre chic" << endl;

    ChiC = Cchi*turbulence->epsilon()/turbulence->k()*c2;

    Pout << "post chic" << endl;


    fvScalarMatrix c2Eqn
    (
        fvm::ddt(rho, c2)
      + mvConvection->fvmDiv(phi, c2)
      - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), c2)
      ==
        //pv2S
        2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(normalizedC)))
      - fvm::Sp(Cchi*rho*turbulence->epsilon()/turbulence->k(), c2)
   //     ,
     //   mesh.solver("Yi")
    );
    c2Eqn.solve("Yi");

    volScalarField ChiStForLib = sdr->ChiSt();

    forAll(ChiStForLib, celli)
    {
        ChiStForLib[celli] = max(ChiStForLib[celli], 10.);
    }
    dimensionedScalar rScc = 1.0 / Scc;

    Info << "reciprocal of progress variable Schmidt number is " << rScc << endl;

    volScalarField muC = (thermo.mu()+rSct * turbulence->mut());

    volScalarField AC = cMax - c0;
    forAll(AC, celli)
    {
        AC[celli] = max(AC[celli], 1e-10);
    }
    
    volScalarField::Boundary& ACBoundary = AC.boundaryFieldRef();
    forAll(AC.boundaryField(), patchi)
    {
        forAll(AC.boundaryField()[patchi], facei)
        {
            ACBoundary[patchi][facei] = max(AC.boundaryField()[patchi][facei], 1e-10);
        }
    }
    Info << "T1" << endl;
    volScalarField T1dt = rho/AC*fvc::ddt(AC);
    Info << "T2" << endl;
    volScalarField T2div = (rho*U/AC) & fvc::grad(AC);
    Info << "T3" << endl;
    volScalarField T3grad = muC/AC*fvc::grad(c)&fvc::grad(AC);
    Info << "T4 end" << endl;

    forAll(c, celli)
    {
        if
        (
            c[celli] < 1e-3
            ||
            Z[celli] < flamelets->ZMinForLibrary()
            ||
            Z[celli] > flamelets->ZMaxForLibrary()
        )
        {
            T1dt[celli] = 0.0;
            T2div[celli] = 0.0;
            T3grad[celli] = 0.0;
        }
    }

        fvScalarMatrix cEqn
        (
            fvm::ddt(rho, c)
          + mvConvection->fvmDiv(phi, c)
          - fvm::laplacian(muC, c)
            ==
            pvS
          + fvm::Sp(T1dt, c)
          + fvm::Sp(T2div, c)
          - T3grad
        );
        cEqn.solve("Yi");
        forAll(c, celli)
        {
            if(c[celli] < 0)
            {
                normalizedC[celli] = 0.0;
                c[celli] = 0;
            }

            if(c[celli] > 1.0)
            {
                normalizedC[celli] = 1.0;
                c[celli] = 1.0;
            }

        }


    Info << "max c = " << max(c).value() << ", max c0 = " << max(c0).value() << ", max cMax = " << max(cMax).value()
        << ", min c = " << min(c).value() << ", min c0 = " << min(c0).value() << ", min cMax = " << min(cMax).value() << endl;


    Info << "max C = " << max(c).value() << endl;
    Info << "min C = " << min(c).value() << endl;

    Info << "max C norm = " << max(normalizedC).value() << endl;
    Info << "min C norm = " << min(normalizedC).value() << endl;

    dimensionedScalar smallPhiC("small", dimDensity/dimTime, SMALL);

