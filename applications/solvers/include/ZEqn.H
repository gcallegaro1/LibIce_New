    
    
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

    Chi = Cchi*turbulence->epsilon()/turbulence->k()*Z2;
    Chi.correctBoundaryConditions();

    fvScalarMatrix Z2Eqn
    (
        fvm::ddt(rho, Z2)
      + mvConvection->fvmDiv(phi, Z2)
      - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), Z2)
      ==
      + 2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(Z)))
      - fvm::Sp(Cchi*rho*turbulence->epsilon()/turbulence->k(), Z2)
    );

    Z2Eqn.solve("Yi");

