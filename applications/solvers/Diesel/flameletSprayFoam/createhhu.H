
/*
    wordList hBoundaryTypes(hs.boundaryField().size());

    const volScalarField::Boundary& tbf = T.boundaryField();

    hBoundaryTypes = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = fixedTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            hBoundaryTypes[patchi] = gradientTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = mixedTotalEnthalpyFvPatchScalarField::typeName;
        }
    }

    volScalarField h
    (
        IOobject
        (
            "enthalpy",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        hBoundaryTypes
    );

    forAll(h, celli)
    {
        forAll(Y, ns)
        {
            scalar Ha = gasProperties[ns].Ha(p[celli], T[celli]);
            h[celli] += Y[ns][celli] * Ha;
        }
    }
    
    volScalarField::Boundary& hBoundary = h.boundaryFieldRef();
    forAll(hBoundary, patchi)
    {
        forAll(hBoundary[patchi], facei)
        {
            forAll(Y, ns)
            {
                scalar Ha = gasProperties[ns].Ha(p.boundaryField()[patchi][facei], T.boundaryField()[patchi][facei]);
                hBoundary[patchi][facei] += Y[ns].boundaryField()[patchi][facei] * Ha;
            }
        }
    }
   
    forAll(T.boundaryField(), patchi)
    {

        const fvPatchScalarField& pT = T.boundaryField()[patchi];
        //fvPatchScalarField& ph = h.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                forAll(Y, ns)
                {
                    mixture += Y[ns].boundaryField()[patchi][facei] * gasProperties[ns];// / gasProperties[ns].W() * gasProperties[ns];
                }
                hBoundary[patchi][facei] = mixture.Ha(pP[facei], pT[facei]);
            }
        }
    }

    h.correctBoundaryConditions();
    
   
    
    scalarField Tfromh(rho.size());

    forAll(Tfromh, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        forAll(Y, ns)
        {
            mixture += Y[ns][celli]*gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
        }

        Tfromh[celli] = mixture.THa(h[celli], p[celli], 800.0);

    }

    Info << "max T = " << max(T).value() << ", min T = " << min(T).value() << endl;
    Info << "max Tfromh = " << max(Tfromh) << ", min Tfromh = " << min(Tfromh) << endl;

    Info << "created, h max = " << max(h).value() << ", h min = " << min(h).value() << endl;
    
    Info << "created, hs max = " << max(hs).value() << ", hs min = " << min(hs).value() << endl;

*/

/********************/


    volScalarField Tu
    (
        IOobject
        (
            "Tu",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        T
    );
    
    Info << "Tu read, max = " << max(Tu).value() << ", min = " << min(Tu).value()  << endl;

    wordList huBoundaryTypes(hs.boundaryField().size());

    const volScalarField::Boundary& tubf = Tu.boundaryField();

    huBoundaryTypes = tubf.types();
        
    forAll(tubf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tubf[patchi]))
        {
            huBoundaryTypes[patchi] = fixedTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tubf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tubf[patchi])
        )
        {
            huBoundaryTypes[patchi] = gradientTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tubf[patchi]))
        {
            huBoundaryTypes[patchi] = mixedTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
    }

    volScalarField hu
    (
        IOobject
        (
            "hu",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        huBoundaryTypes
    );

   // hu.internalField() = 0.0;

    forAll(rho, celli)
    {
        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            hu[celli] += Yunb[ns] * gasProperties[ns].Ha(p[celli], Tu[celli]);
        }
    }
    
    volScalarField::Boundary& huBoundary = hu.boundaryFieldRef();
    
    forAll(huBoundary, patchi)
    {

        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        forAll(huBoundary[patchi], facei)
        {

            huBoundary[patchi][facei] = 0.0;

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }


            forAll(Yunb, ns)
            {
                huBoundary[patchi][facei] += Yunb[ns] * gasProperties[ns].Ha(pP[facei], Tu.boundaryField()[patchi][facei]);
            }

        }
    }

    Info << "pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

    hu.correctBoundaryConditions();

    Info << "hu.correctBoundaryConditions()" << endl;

    scalarField Tufromh(rho.size());

    forAll(Tufromh, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
        }

        Tufromh[celli] = mixture.THa(hu[celli], p[celli], 800.0);
    }

    Info << "max TU = " << max(Tu).value() << ", min TU = " << min(Tu).value() << endl;
    Info << "max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

    volScalarField rhou
    (
        IOobject
        (
            "rhou",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("rhouValue", dimDensity, 0.0)
    );

    volScalarField muu
    (
        IOobject
        (
            "muu",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("muuvalue", dimMass/dimLength/dimTime, 0.0)
    );

    volScalarField alphau
    (
        IOobject
        (
            "alphau",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("alphau", thermo.alpha().dimensions(), 0.0)
    );

    volScalarField kappau
    (
        IOobject
        (
            "kappau",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("kappau", thermo.kappa()().dimensions(), 0.0)
    );

    volScalarField Cpu
    (
        IOobject
        (
            "Cpu",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("Cpu", thermo.Cp()().dimensions(), 0.0)
    );

    volScalarField Cvu
    (
        IOobject
        (
            "Cvu",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("Cpu", thermo.Cv()().dimensions(), 0.0)
    );

    
    Info << "create rhou, max p = " << max(p).value() << ", min p = " << min(p).value() << ", max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;
    forAll(Ytracers, kk)
    {
        Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
        Info << Y[kk].name() << ", max = " << max(Y[kk]).value() << ", min = " << min(Y[kk]).value()  << endl;
    }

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
            mixture += Yunb[ns]*gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
            //muu[celli] += Yunb[ns] * composition.mu(ns, p[celli], Tu[celli]);
            //alphau[celli] += Yunb[ns] * composition.alphah(ns, p[celli], Tu[celli]);
            //kappau[celli] += Yunb[ns] * composition.kappa(ns, p[celli], Tu[celli]); 
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);
        alphau[celli] = mixture.alphah(p[celli], Tu[celli]);
        kappau[celli] = mixture.kappa(p[celli], Tu[celli]);
        muu[celli] = mixture.mu(p[celli], Tu[celli]);
        Cpu[celli] = mixture.Cp(p[celli], Tu[celli]);
        Cvu[celli] = mixture.Cv(p[celli], Tu[celli]);

    }

    
    volScalarField::Boundary& rhouBoundary = rhou.boundaryFieldRef();
    volScalarField::Boundary& alphauBoundary = alphau.boundaryFieldRef();
    volScalarField::Boundary& muuBoundary = muu.boundaryFieldRef();
    volScalarField::Boundary& CpuBoundary = Cpu.boundaryFieldRef();
    volScalarField::Boundary& CvuBoundary = Cvu.boundaryFieldRef();
    volScalarField::Boundary& kappauBoundary = kappau.boundaryFieldRef();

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
                mixture += Yunb[ns]*gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
               // alphau.boundaryFieldRef()[patchi][facei] += Yunb[ns] * composition.alphah(ns, p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
              //  muu.boundaryFieldRef()[patchi][facei] += Yunb[ns] * composition.mu(ns, p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
               // kappau.boundaryFieldRef()[patchi][facei] += Yunb[ns] * composition.kappa(ns, p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            }

            rhouBoundary[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            alphauBoundary[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            muuBoundary[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            CpuBoundary[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            CvuBoundary[patchi][facei] = mixture.Cv(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            
            kappauBoundary[patchi][facei] = mixture.kappa(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        }

    }

    Info << "max rhou = " << max(rhou.internalField()) << ", min rhou = " << min(rhou.internalField()) << endl;
    Info << "max rhou = " << max(rhou) << ", min rhou = " << min(rhou) << endl;
    Info << "max rho = " << max(rho.internalField()) << ", min rho = " << min(rho.internalField()) << endl;
    Info << "max rho = " << max(rho) << ", min rho = " << min(rho) << endl;

    //fields.add(hea);
    fields.add(hu);
    
    hu.correctBoundaryConditions();
    
    Info << "created, hu max = " << max(hu).value() << ", hu min = " << min(hu).value() << endl;
