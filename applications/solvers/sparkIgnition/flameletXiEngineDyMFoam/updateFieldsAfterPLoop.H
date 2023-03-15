// * * * Update rhou and rhob fields after pressure loops * * * //


//- Update rhou, alphau, muu, Cpu, kappau internalFields

forAll(rhou, celli)
{
    gasMixtureProperties mixture = 0.0 * gasProperties[0];

    scalarField Yunb(Y.size());
    forAll(Yunb, kk)
    {
        Yunb[kk] = Ytracers[kk][celli];
    }

    forAll(Yunb, ns)
    {
        mixture += Yunb[ns] * gasProperties[ns];
    }

    rhou[celli] = mixture.rho(p[celli], Tu[celli]);
    alphau[celli] = mixture.alphah(p[celli], Tu[celli]);
    muu[celli] = mixture.mu(p[celli], Tu[celli]);
    Cpu[celli] = mixture.Cp(p[celli], Tu[celli]);
    kappau[celli] = mixture.kappa(p[celli], Tu[celli]);
}



//- Update rhou, alphau, muu, Cpu, kappau boundaryFields

volScalarField::Boundary& rhoub = rhou.boundaryFieldRef();
volScalarField::Boundary& alphaub = alphau.boundaryFieldRef();
volScalarField::Boundary& muub = muu.boundaryFieldRef();
volScalarField::Boundary& Cpub = Cpu.boundaryFieldRef();
volScalarField::Boundary& kappaub = kappau.boundaryFieldRef();

forAll(rhou.boundaryField(), patchi)
{

    forAll(rhou.boundaryField()[patchi], facei)
    {

        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];
        }

        rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        alphaub[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        muub[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        Cpub[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);            
        kappaub[patchi][facei] = mixture.kappa(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
    }

}

rhou.correctBoundaryConditions();



//- Update rhob internalField

forAll(rhob, celli)
{
    gasMixtureProperties mixture = 0.0 * gasProperties[0];

    scalarField Yb(Y.size(), 0.0);
    forAll(Yb, kk)
    {
        Yb[kk] = Yburnt[kk][celli];
    }

    forAll(Yb, ns)
    {
        mixture += Yb[ns]*gasProperties[ns];
    }
    
    rhob[celli] = mixture.rho(p[celli], Tb[celli]);
}

rhob.correctBoundaryConditions();



//- Info

Info << "Post P loop updates: " << endl;
Info << "-> rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
Info << "-> rhou max = " << max(rhou).value() << ", rhou min = " << min(rhou).value() << endl;
Info << "-> rhob max = " << max(rhob).value() << ", rhob min = " << min(rhob).value() << endl;


