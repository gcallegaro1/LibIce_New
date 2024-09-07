

{


/*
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
*/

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

    #ifdef _dualFuelRIF

    fvScalarMatrix ZFuel2Eqn
    (
        fvm::ddt(rho, ZFuel2)
      + mvConvection->fvmDiv(phi, ZFuel2)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), ZFuel2)
      ==
        fvOptions(rho, ZFuel2)
    );

    ZFuel2Eqn.solve("Yi");
    
    ZGlobal = Z + ZFuel2;
    
    #endif

    Chi = Cchi*turbulence->epsilon()/turbulence->k()*Z2;
    Chi.correctBoundaryConditions();

    fvScalarMatrix Z2Eqn
    (
        fvm::ddt(rho, Z2)
      + mvConvection->fvmDiv(phi, Z2)
      - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), Z2)
      ==
      #ifdef _dualFuelRIF
      + 2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(ZGlobal)))
      #else
      + 2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(Z)))
      #endif
      - fvm::Sp(Cchi*rho*turbulence->epsilon()/turbulence->k(), Z2)
    );

    Z2Eqn.solve("Yi");

    
    #ifndef _dualFuelRIF
    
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
    
    #endif

}


for(label nf = 0; nf < nFlamelets; nf++)
{

    if
    (
        nf <= curFlameletIndex
    )
    {

        volScalarField& Fii = Fi[nf];
        volScalarField& Ifi = If[nf];
        dimensionedScalar isF("zero", dimless, 0.0);
        if(nf == curFlameletIndex)
        {
            isF = 1.0;
        }


        solve
        (
            fvm::ddt(rho, Fii)
          + mvConvection->fvmDiv(phi, Fii)
          - fvm::laplacian((thermo.mu() + rSct * turbulence->mut()), Fii)
          ==
            fvOptions(rho, Fii)
          #ifdef _withSpray
          + isF * parcels.Srho()
          #endif
            ,
            "Yi"
        );
    }
}

#ifdef _dualFuelRIF

for(label nf = nFlamelets; nf < nTotalFlamelets; nf++)
{
    volScalarField& Fii = Fi[nf];
    volScalarField& Ifi = If[nf];
    dimensionedScalar isF("zero", dimless, 0.0);
    if(nf == curFlameletIndexFuel2)
    {
        isF = 1.0;
    }


    solve
    (
        fvm::ddt(rho, Fii)
      + mvConvection->fvmDiv(phi, Fii)
      - fvm::laplacian((thermo.mu() + rSct * turbulence->mut()), Fii)
      ==
        fvOptions(rho, Fii)
        ,
        "Yi"
    );
}


#endif

#ifdef _dualFuelRIF

volScalarField sumIf = 0.0 * If[0];
volScalarField sumFi = Fi[0];
for(label nf = 1; nf < nTotalFlamelets; nf++)
{
    if(activeFlamelets[nf])
    {
        sumFi += Fi[nf];
    }
}

for(label nf = 1; nf < nTotalFlamelets; nf++)
{

    if(activeFlamelets[nf])
    {
        forAll(ZGlobal, celli)
        {
            if(ZGlobal[celli] > 1e-5)
            {
                If[nf][celli] = Fi[nf][celli] / (ZGlobal[celli] + SMALL);
            }
            else
            {
                If[nf][celli] = 0.0;
            }
        }
        sumIf += If[nf];
    }
}


#else

volScalarField sumIf = 0.0 * If[0];
volScalarField sumFi = Fi[0];
for(label nf = 1; nf < nFlamelets; nf++)
{
    if(activeFlamelets[nf])
    {
        sumFi += Fi[nf];
    }
}

for(label nf = 1; nf < nFlamelets; nf++)
{

    if(activeFlamelets[nf])
    {
        forAll(Z, celli)
        {
            if(Z[celli] > 1e-5)
            {
                If[nf][celli] = Fi[nf][celli] / (Z[celli] + SMALL);
            }
            else
            {
                If[nf][celli] = 0.0;
            }
        }
        sumIf += If[nf];
    }
}

#endif

If[0] = 1.0 - sumIf;

Info << "Max If[0] = " << max(If[0].internalField()) << ", min If[0] = " << min(If[0].internalField()) << endl;

