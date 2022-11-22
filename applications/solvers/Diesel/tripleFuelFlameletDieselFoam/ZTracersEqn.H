{

    scalar evapCoeff = 1.0;
    
    if(flamelets.assumeMixingLine())
    {
        evapCoeff = 0.0;
    }

    forAll(Ztracers, i)
    {
        volScalarField& Zi = Ztracers[i];

        fvScalarMatrix ZiEqn
        (
            fvm::ddt(rho, Zi)
          + mvConvection->fvmDiv(phi, Zi)
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Zi)
          ==
            fvOptions(rho, Zi)
          #ifdef _withSpray
          + evapCoeff * parcels.SrhoPerInjector(i)
          #endif
        );
        
        ZiEqn.solve("Yi");
    }


}
