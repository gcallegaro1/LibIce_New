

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
        if(celli == 0)
        {
            Info << "celli = " << celli << endl;
        }

        forAll(Y, ns)
        {
        
            scalar Ha = gasProperties[ns].Ha(p[celli], T[celli]);
            h[celli] += Y[ns][celli] * Ha;
            
            if(celli == 0)
            {
                Info << "Ha = " << Ha << ", Y = " << Y[ns][celli] << ", T = " << T[celli] << endl;
            }
        }
    }

    volScalarField::Boundary& hBoundary = h.boundaryFieldRef();
    forAll(hBoundary, patchi)
    {
        forAll(hBoundary[patchi], facei)
        {
            if(facei == 0)
            {
                Info << "facei = " << facei << endl;
            }
            
            forAll(Y, ns)
            {
                scalar Ha = gasProperties[ns].Ha(p.boundaryField()[patchi][facei], T.boundaryField()[patchi][facei]);
                hBoundary[patchi][facei] += Y[ns].boundaryField()[patchi][facei] * Ha;
                if(facei == 0)
                {
                    Info << "Ha = " << Ha << ", Y = " << Y[ns].boundaryField()[patchi][facei] << ", T = " << T.boundaryField()[patchi][facei] << endl;
                }                    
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
                    mixture += Y[ns].boundaryField()[patchi][facei] * gasProperties[ns];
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
            mixture += Y[ns][celli]*gasProperties[ns];
        }

        Tfromh[celli] = mixture.THa(h[celli], p[celli], 800.0);

    }

    Pout << "max T = " << max(T).value() << ", min T = " << min(T).value() << endl;
    Pout << "max Tfromh = " << max(Tfromh) << ", min Tfromh = " << min(Tfromh) << endl;

    Pout << "created, h max = " << max(h).value() << ", h min = " << min(h).value() << endl;

    Pout << "created, hs max = " << max(hs).value() << ", hs min = " << min(hs).value() << endl;

    fields.add(h);
