tauDelay
= 
(
    flamelets->ignDly
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        ChiSt,
        tuCut,
        p,
        ShSource
    )
);

forAll(tauDelay, celli)
{
    if(Tu[celli] < flamelets->tMinForLibrary())
    {
        tauDelay[celli] = GREAT;
    }
    if(Z[celli] < flamelets->ZMinForLibrary())
    {
        tauDelay[celli] = GREAT;
    }
    if(Z[celli] > flamelets->ZMaxForLibrary())
    {
        tauDelay[celli] = GREAT;
    }

}


solve
(
    fvm::ddt(rho, YI)
  + mvConvection->fvmDiv(phi, YI)
  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), YI)
  ==
    rho/tauDelay
    ,
    "Yi"
);

solve
(
    fvm::ddt(rho, YIunb)
  + mvConvection->fvmDiv(phi, YIunb)
  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), YIunb)
  ==
    b*rho/tauDelay
    ,
    "Yi"
);


Info << "max YI = " << max(YI).value() << endl;

forAll(YI, celli)
{
    YI[celli] = min(1.0, max(0.0, YI[celli]));
    YIunb[celli] = min(1.0, max(0.0, YIunb[celli]));
}

YIunb.correctBoundaryConditions();

