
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
        

        fvScalarMatrix cFreshEqn
        (
            fvm::ddt(rho, cFresh)
          + mvConvection->fvmDiv(phi, cFresh)
          - fvm::laplacian(muC, cFresh)
          ==
            b*pvS
        );

        labelList burnedCells(0);
        scalarField burnedCFreshValue(0);

        forAll(cFresh, celli)
        {
            if(b[celli] < 1e-2)
            {
                burnedCells.append(celli);
                burnedCFreshValue.append(0);                
            }
        }        
        
        cFreshEqn.setValues(burnedCells, burnedCFreshValue);
                 
        cFreshEqn.solve();                
        
        	
    }
    
