    forAll(ZFuels, fi)
    {
        label gasId = parcels.composition().localToCarrierId(0,fi);
        
        Info << "Y name = " << Y[gasId].name() << endl;
        
        solve
        (
            fvm::ddt(rho, ZFuels[fi])
          + mvConvection->fvmDiv(phi, ZFuels[fi])
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuels[fi])
          ==
            fvOptions(rho, ZFuels[fi])
          #ifdef _withSpray
          + parcels.Srho(gasId)
          #endif
            ,
            "Yi"
        );
    }


