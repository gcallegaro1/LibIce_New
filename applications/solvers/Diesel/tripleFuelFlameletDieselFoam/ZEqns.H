        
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
    
    
    volScalarField::Internal SrhoFuel1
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
    );
    
    forAll(fuel1Index, f1i)
    {
        SrhoFuel1 += parcels.Srho(fuel1Index[f1i]);
    }
    
    fvScalarMatrix ZFuel1Eqn
    (
        fvm::ddt(rho, ZFuel1)
      + mvConvection->fvmDiv(phi, ZFuel1)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel1)
      ==
        fvOptions(rho, ZFuel1)
      #ifdef _withSpray
//       + parcels.Srho(fuel1Index)
      + SrhoFuel1
      #endif
    );
    
    ZFuel1Eqn.solve("Yi");
    
    volScalarField::Internal SrhoFuel2
    (
        IOobject
        (
            "SrhoFuel2",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0)
    );

    forAll(fuel2Index, f2i)
    {
        SrhoFuel2 += parcels.Srho(fuel2Index[f2i]);
    }
    
    fvScalarMatrix ZFuel2Eqn
    (
        fvm::ddt(rho, ZFuel2)
      + mvConvection->fvmDiv(phi, ZFuel2)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel2)
      ==
        fvOptions(rho, ZFuel2)
      #ifdef _withSpray
//       + parcels.Srho(fuel2Index)
      + SrhoFuel2
      #endif
    );
    
    ZFuel2Eqn.solve("Yi");   
    
    volScalarField::Internal SrhoFuel3
    (
        IOobject
        (
            "SrhoFuel3",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0)
    );

    forAll(fuel3Index, f3i)
    {
        SrhoFuel3 += parcels.Srho(fuel3Index[f3i]);
    }
    
    fvScalarMatrix ZFuel3Eqn
    (
        fvm::ddt(rho, ZFuel3)
      + mvConvection->fvmDiv(phi, ZFuel3)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel3)
      ==
        fvOptions(rho, ZFuel3)
      #ifdef _withSpray
//       + parcels.Srho(fuel2Index)
      + SrhoFuel3
      #endif
    );
    
    ZFuel3Eqn.solve("Yi");   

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
