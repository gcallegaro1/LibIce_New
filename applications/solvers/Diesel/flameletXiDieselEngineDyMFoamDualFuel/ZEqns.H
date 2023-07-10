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

    Z2.max(0.0);

    Info << "max Z2 = " << max(Z2).value() << endl;
    Info << "min Z2 = " << min(Z2).value() << endl;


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

    Z.max(0.0);

    Info << "max Z = " << max(Z).value() << endl;
    Info << "min Z = " << min(Z).value() << endl;
    
    
    /*volScalarField::Internal SrhoFuel1
    (
        IOobject
        (
            "SrhoFuel1",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0)
    );*/
    
    fvScalarMatrix ZFuel1Eqn
    (
        fvm::ddt(rho, ZFuel1)
      + mvConvection->fvmDiv(phi, ZFuel1)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel1)
      ==
        fvOptions(rho, ZFuel1)
      #ifdef _withSpray
       + parcels.Srho()
      #endif
    );
    
    ZFuel1Eqn.solve("Yi");

    ZFuel1.max(0.0);

    Info << "max Z Fuel1= " << max(ZFuel1).value() << endl;
    Info << "min Z Fuel1= " << min(ZFuel1).value() << endl;
    
    fvScalarMatrix ZFuel2Eqn
    (
        fvm::ddt(rho, ZFuel2)
      + mvConvection->fvmDiv(phi, ZFuel2)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel2)
      ==
        fvOptions(rho, ZFuel2)
      //#ifdef _withSpray
       //+ parcels.Srho(fuel2Index)
      //#endif
    );
    
    ZFuel2Eqn.solve("Yi"); 

    ZFuel2.max(0.0);

    Info << "max Z Fuel2= " << max(ZFuel2).value() << endl;
    Info << "min Z Fuel2= " << min(ZFuel2).value() << endl;  

    Chi = Cchi*turbulence->epsilon()/turbulence->k()*Z2;
    Chi.correctBoundaryConditions();


    /*forAll(ZFuels, fi) //GGG: old
    {
        solve
        (
            fvm::ddt(rho, ZFuels[fi])
          + mvConvection->fvmDiv(phi, ZFuels[fi])
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuels[fi])
          ==
            dieselSpray.evaporationSource(dieselSpray.liquidToGasIndex()[fi]),
            mesh.solver("Yi")
        );
    }*/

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