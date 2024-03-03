
// fields for knock

    volScalarField TuFresh
    (
        IOobject
        (
            "TuFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        T
    );
    
    Info << "Tu read, max = " << max(TuFresh).value() << ", min = " << min(TuFresh).value()  << endl;

    wordList huFreshBoundaryTypes(hs.boundaryField().size());

    const volScalarField::Boundary& tubfFresh = TuFresh.boundaryField();

    huFreshBoundaryTypes = tubfFresh.types();

    forAll(tubfFresh, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tubfFresh[patchi]))
        {
            huFreshBoundaryTypes[patchi] = fixedTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tubfFresh[patchi])
         || isA<fixedGradientFvPatchScalarField>(tubfFresh[patchi])
        )
        {
            huFreshBoundaryTypes[patchi] = gradientTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tubfFresh[patchi]))
        {
            huFreshBoundaryTypes[patchi] = mixedTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
    }

    volScalarField huFresh
    (
        IOobject
        (
            "huFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        huFreshBoundaryTypes
    );

    volScalarField::Internal& huFi = huFresh;
    scalarField& huFiIF = huFi;
    huFiIF = 0.0;

    forAll(rho, celli)
    {
        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            huFresh[celli] += Yunb[ns] * gasProperties[ns].Ha( p[celli], Tu[celli]);
        }
    }

    volScalarField::Boundary& huFb = huFresh.boundaryFieldRef();

    forAll(huFresh.boundaryField(), patchi)
    {

        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        forAll(huFresh.boundaryField()[patchi], facei)
        {

            huFb[patchi][facei] = 0.0;

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }


            forAll(Yunb, ns)
            {
                huFb[patchi][facei] += Yunb[ns] * gasProperties[ns].Ha(pP[facei], Tu.boundaryField()[patchi][facei]);
            }

        }
    }

    Info << "pre huFresh: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

    huFresh.correctBoundaryConditions();

    forAll(huFresh, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]*gasProperties[ns];
        }

    }

    Info << "max TuFresh = " << max(TuFresh.internalField()) << ", min TU = " << min(TuFresh.internalField()) << endl;

    volScalarField rhouFresh
    (
        IOobject
        (
            "rhouFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("rhouValue", dimDensity, 0.0)
    );

    volScalarField muuFresh
    (
        IOobject
        (
            "muuFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("muuvalue", dimMass/dimLength/dimTime, 0.0)
    );

    volScalarField alphauFresh
    (
        IOobject
        (
            "alphauFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("alphau", thermo.alpha().dimensions(), 0.0)
    );

    volScalarField kappauFresh
    (
        IOobject
        (
            "kappauFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("kappau", thermo.kappa()().dimensions(), 0.0)
    );

    volScalarField CpuFresh
    (
        IOobject
        (
            "CpuFresh",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("Cpu", thermo.Cp()().dimensions(), 0.0)
    );

    forAll(Ytracers, kk)
    {
        Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
        Info << Y[kk].name() << ", max = " << max(Y[kk]).value() << ", min = " << min(Y[kk]).value()  << endl;
    }

    forAll(rhouFresh, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]*gasProperties[ns];
        }

        rhouFresh[celli] = mixture.rho(p[celli], TuFresh[celli]);
        alphauFresh[celli] = mixture.alphah(p[celli], TuFresh[celli]);
        kappauFresh[celli] = mixture.kappa(p[celli], TuFresh[celli]);
        muuFresh[celli] = mixture.mu(p[celli], TuFresh[celli]);
        CpuFresh[celli] = mixture.Cp(p[celli], TuFresh[celli]);

    }

    volScalarField::Boundary& rhouFb = rhouFresh.boundaryFieldRef();
    volScalarField::Boundary& alphauFb = alphauFresh.boundaryFieldRef();
    volScalarField::Boundary& muuFb = muuFresh.boundaryFieldRef();
    volScalarField::Boundary& CpuFb = CpuFresh.boundaryFieldRef();
    volScalarField::Boundary& kappauFb = kappauFresh.boundaryFieldRef();

    forAll(rhouFresh.boundaryField(), patchi)
    {

        forAll(rhouFresh.boundaryField()[patchi], facei)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns]*gasProperties[ns];
            }

            rhouFb[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
            alphauFb[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
            muuFb[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
            CpuFb[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
            kappauFb[patchi][facei] = mixture.kappa(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
        }

    }

    Info << "max rhou = " << max(rhouFresh.internalField()) << ", min rhou = " << min(rhouFresh.internalField()) << endl;
    Info << "max rho = " << max(rho.internalField()) << ", min rho = " << min(rho.internalField()) << endl;

    fields.add(huFresh);    
