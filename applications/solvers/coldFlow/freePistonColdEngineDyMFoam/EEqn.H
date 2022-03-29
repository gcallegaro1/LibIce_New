{
    
    volScalarField& he = thermo.he();

    fvScalarMatrix EEqn
    (
        fvm::ddt(rho, he) + mvConvection->fvmDiv(phi, he)
      //+ fvc::ddt(rho, K) + fvc::div(phi, K)
      + (
            he.name() == "e"
          ? fvc::div
            (
                fvc::absolute(phi/fvc::interpolate(rho), U),
                p,
                "div(phiv,p)"
            )
          : -dpdt
          //: -DpDt
        )
      + thermophysicalTransport->divq(he)
     ==
        rho*(U&g)
    #ifdef _withSpray        
      + parcels.Sh(he)
    #endif      
      //+ radiation->Sh(thermo, he)
      + gasExchange->sH()
      + heatReleaseComb->qComb()
      + fvOptions(rho, he)
    );

    EEqn.relax();

    fvOptions.constrain(EEqn);

    EEqn.solve();

    fvOptions.correct(he);

    thermo.correct();
    //radiation->correct();

    Info<< "T gas min/max   " << min(T).value() << ", "
        << max(T).value() << endl;
        
    cycleRoHR += fvc::domainIntegrate(heatReleaseComb->qComb()).value()*runTime.deltaTValue();
            
}
