{

    scalar evapCoeff = 1.0;
    
    if(!includeEvaporationOnUnburnedTemperature)
    {
        evapCoeff = 0.0;
    }

    forAll(Ztracers, i)
    {

        //volScalarField sevapI = 0.0 * dieselSpray.evaporationSourcePerInjector(i, 0);
        //forAll(Y, ns)
        //{
        //    sevapI += parcels.evaporationSourcePerInjector(i, ns);
        //}

        volScalarField& Zi = Ztracers[i];

        solve
        (
            fvm::ddt(rho, Zi)
          + mvConvection->fvmDiv(phi, Zi)
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Zi)
          ==
            evapCoeff*parcels.SrhoPerInjector(i),
            "Yi"
        );
    


    }


}
