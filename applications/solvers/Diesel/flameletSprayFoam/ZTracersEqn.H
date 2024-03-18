{

    scalar evapCoeff = 1.0;
    
    if(flamelets->assumeMixingLine())
    {
        evapCoeff = 0.0;
    }

    forAll(Ztracers, i)
    {
     //   volScalarField sevapI = 0.0 * dieselSpray.evaporationSourcePerInjector(i, 0);
      //  forAll(Y, ns)
       // {
      //      sevapI += dieselSpray.evaporationSourcePerInjector(i, ns);
      //  }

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
