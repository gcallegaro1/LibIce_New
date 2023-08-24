forAll(SPDFCp, kk)
{

    volScalarField& cpi = SPDFCp[kk];
    volScalarField& rhoi = SPDFrho[kk];
    const PtrList<volScalarField>& Yii = SPDFY[kk];

    forAll(cpi, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli]  * gasProperties[ns];
        }

        cpi[celli] = mixture.Cp(p[celli],SPDFT[kk][celli]);
        rhoi[celli] = mixture.rho(p[celli], SPDFT[kk][celli]);

    }

    volScalarField::Boundary& cpib = cpi.boundaryFieldRef();
    volScalarField::Boundary& rhoib = rhoi.boundaryFieldRef();

    forAll(cpi.boundaryField(), patchi)
    {
        forAll(cpi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns];
            }

            cpib[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei],SPDFT[kk].boundaryField()[patchi][facei]);
            rhoib[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], SPDFT[kk].boundaryField()[patchi][facei]);
        }
    }

}


forAll(SPDFCpu, kk)
{

    volScalarField& cpi = SPDFCpu[kk];
    volScalarField& rhoi = SPDFrhou[kk];
    volScalarField& Ti = SPDFTu[kk];
    const PtrList<volScalarField>& Yii = SPDFYtracers[kk];

    forAll(cpi, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli] * gasProperties[ns];
        }

        cpi[celli] = mixture.Cp(p[celli], Ti[celli]);
        rhoi[celli] = mixture.rho(p[celli], Ti[celli]);

    }

    volScalarField::Boundary& cpib = cpi.boundaryFieldRef();
    volScalarField::Boundary& rhoib = rhoi.boundaryFieldRef();

    forAll(cpi.boundaryField(), patchi)
    {
        forAll(cpi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns];
            }

            cpib[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            rhoib[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
        }
    }

}
