    
    
    fvScalarMatrix ZEqn
    (
        fvm::ddt(rho, Z)
      + mvConvection->fvmDiv(phi, Z)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Z)
      ==
        fvOptions(rho, Z)
      #ifdef _withSpray
      + parcels.Srho()
      #endif
    );
   
    

    ZEqn.solve("Yi");

    dimensionedScalar smallK("smallK", turbulence->k()().dimensions(), SMALL);

    Chi = Cchi*turbulence->epsilon()/(turbulence->k() + smallK)*Z2;
    Chi.correctBoundaryConditions();

    //#ifndef _withSpray
    
    fvScalarMatrix Z2Eqn
    (
        fvm::ddt(rho, Z2)
      + mvConvection->fvmDiv(phi, Z2)
      - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), Z2)
      ==
      + 2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(Z)))
      - fvm::Sp(Cchi*rho*turbulence->epsilon()/(turbulence->k() + smallK), Z2)
    );

    Z2Eqn.solve("Yi");

    /*
    #else
    
    volScalarField::Internal rhoS = parcels.Srho();
    
    volScalarField::Internal z2EvapSource = 0.0*parcels.Srho();
    
    forAll(z2EvapSource, celli)
    {
        z2EvapSource[celli] = rhoS[celli] * (1.0-2.0*Z[celli])/(Z[celli]+SMALL);
    }
    
    fvScalarMatrix Z2Eqn
    (
        fvm::ddt(rho, Z2)
      + mvConvection->fvmDiv(phi, Z2)
      - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), Z2)
      ==
      + 2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(Z)))
      - fvm::Sp(Cchi*rho*turbulence->epsilon()/turbulence->k(), Z2)
    );
    
    if(includeSprayOnVariance)
    {
        Z2Eqn == fvm::Sp(z2EvapSource, Z2);
    }

    #endif 
    */
        

