
{
    volScalarField& he = thermo_.he();
    volSymmTensorField Teff = - turbulence_->devRhoReff();

    URel_ == U_;
    MRF_.makeRelative(URel_);
    
    //surfaceScalarField phiv(linearInterpolate(U) & mesh.Sf());
    surfaceScalarField phiv(phi_/fvc::interpolate(rho_));
    

    fvScalarMatrix EEqn
    (        
        fvm::ddt(rho_, he) 
      + fvc::ddt(rho_, K_)
      + fvm::div(phi_, he)
      + (
            he.name() == "e"
          ? fvc::div(phi_, volScalarField("Ek", K_+p_/rho_), "div(phi,Ek)")
            + fvc::div(phiv - phi_/fvc::interpolate(rho_), p_, "div(phiv,p)")
          : fvc::div(phi_, K_) 
	        + fvc::div(phiv - phi_/fvc::interpolate(rho_), p_, "div(phiv,p)")
            -dpdt_ -fvc::div( Teff.T() & U_ ) + fvc::div( p_*(U_-URel_))
        )
      - fvm::laplacian(turbulence_->alphaEff(), he)
     ==
        fvOptions_(rho_, he)
    );
       
    EEqn.relax();

    fvOptions_.constrain(EEqn);

    EEqn.solve();

    fvOptions_.correct(he);

    thermo_.correct();
}
