     fvScalarMatrix ZFuel1Eqn
    (
        fvm::ddt(rho, ZFuel1)
      + mvConvection->fvmDiv(phi, ZFuel1)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel1)
      ==
        fvOptions(rho, ZFuel1)
      #ifdef _withSpray
      +  parcels.SYi(fuel1Index, ZFuel1)
      #endif
    );

    ZFuel1Eqn.solve("Yi");
   
    fvScalarMatrix ZFuel2Eqn
    (
        fvm::ddt(rho, ZFuel2)
      + mvConvection->fvmDiv(phi, ZFuel2)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel2)
      ==
        fvOptions(rho, ZFuel2)
      #ifdef _withSpray
      +  parcels.SYi(fuel2Index, ZFuel2)
      #endif
    );

    ZFuel2Eqn.solve("Yi");

