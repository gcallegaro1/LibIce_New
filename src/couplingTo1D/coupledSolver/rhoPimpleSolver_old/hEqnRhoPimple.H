{
    volScalarField& he_ = thermo_.he();

    fvScalarMatrix EEqn
    (
        fvm::ddt(rho_, he_) + fvm::div(phi_, he_)
      + fvc::ddt(rho_, K_) + fvc::div(phi_, K_)
      + (
            he_.name() == "e"
          ? fvc::div
            (
                fvc::absolute(phi_/fvc::interpolate(rho_), U_),
                p_,
                "div(phiv,p)"
            )
          : -dpdt_
        )
      - fvm::laplacian(turbulence_->alphaEff(), he_)
     ==
        fvOptions_(rho_, he_)
    );

    EEqn.relax();

    fvOptions_.constrain(EEqn);

    EEqn.solve();

    fvOptions_.correct(he_);

    thermo_.correct();
}
