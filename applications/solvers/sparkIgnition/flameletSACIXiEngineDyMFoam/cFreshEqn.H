
    // solve equation for cFresh 
    
    {
    
        tmp<volScalarField> tmuC(new volScalarField("muC", turbulence->mut()));

        volScalarField& muC = tmuC.ref();

        forAll(pvS, celli)
        {
            if(TuFresh[celli] < flamelets->tMinForLibrary())
            {
                pvS[celli] = 0;
            }
            if(Z[celli] < flamelets->ZMinForLibrary())
            {
                pvS[celli] = 0;
            }

            if(Z[celli] > flamelets->ZMaxForLibrary())
            {
                pvS[celli] = 0;
            }
        }

        Info << "pvs max = " << max(pvS).value() << endl;

        muC = thermo.mu()+rScc * turbulence->mut();

        Info << "pre c Fresh Eqn, max = " << max(c).value() << ", min = " << min(c).value() << endl;

        solve
        (
            fvm::ddt(rho, cFresh)
          + mvConvection->fvmDiv(phi, cFresh)
          - fvm::laplacian(muC, cFresh)
          ==
            b*pvS
        );
        	
    }
    
