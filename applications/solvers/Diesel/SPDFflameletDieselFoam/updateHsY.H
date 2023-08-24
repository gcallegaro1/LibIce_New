{

    // chemical species

    volScalarField Yt = 0.0*Y[0];
    label inertIndex = 0.0;

    forAll(Y, ns)
    {
        if(Y[ns].name() != inertSpecie)
        {

            Y[ns] *= 0.0;

            for(label kk = 0; kk < nStochasticFields; kk++)
            {
                Y[ns] += SPDFY[kk][ns];
            }

            Y[ns] /= scalar(nStochasticFields);
            Y[ns].max(0.0);

    //        Info << Y[ns].name() << ", max = " << max( Y[ns].internalField() )  << ", min = " << min( Y[ns].internalField() ) << endl;
            Info << Y[ns].name() << ", max = " << max( Y[ns] ).value()  << ", min = " << min( Y[ns] ).value() << endl;

            Y[ns].correctBoundaryConditions();
            Yt += Y[ns];
        }
        else
        {
            inertIndex = ns;
        }

    }

    Y[inertIndex] = 1.0 - Yt;
    Y[inertIndex].max(0.0);
    Y[inertIndex].correctBoundaryConditions();

    // tracers of the chemical species

    volScalarField Yttracers = 0.0*Y[0];

    forAll(Y, ns)
    {
        if(Y[ns].name() != inertSpecie)
        {

            Ytracers[ns] *= 0.0;

            for(label kk = 0; kk < nStochasticFields; kk++)
            {
                Ytracers[ns] += SPDFYtracers[kk][ns];
            }

            Ytracers[ns] /= scalar(nStochasticFields);
            Ytracers[ns].max(0.0);

    //        Info << Y[ns].name() << ", max = " << max( Y[ns].internalField() )  << ", min = " << min( Y[ns].internalField() ) << endl;
            Info << Ytracers[ns].name() << ", max = " << max( Ytracers[ns] ).value()  << ", min = " << min( Ytracers[ns] ).value() << endl;

            Ytracers[ns].correctBoundaryConditions();
            Yttracers += Ytracers[ns];
        }
        else
        {
            inertIndex = ns;
        }

    }

    Ytracers[inertIndex] = 1.0 - Yttracers;
    Ytracers[inertIndex].max(0.0);
    Ytracers[inertIndex].correctBoundaryConditions();


    forAll(Youtput, ns)
    {

        Youtput[ns] *= 0.0;

        for(label kk = 0; kk < nStochasticFields; kk++)
        {
            Youtput[ns] += SPDFYoutput[kk][ns];
        }

        Youtput[ns] /= scalar(nStochasticFields);
        Youtput[ns].max(0.0);

        Info << Youtput[ns].name() << ", max = " << max( Youtput[ns] ).value()  << ", min = " << min( Youtput[ns] ).value() << endl;

        Youtput[ns].correctBoundaryConditions();
    }
    // progress variable

    c *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        c += SPDFc[kk];
    }

    c /= scalar(nStochasticFields);

    c.correctBoundaryConditions();

    normalizedC *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        normalizedC += SPDFnormalizedC[kk];
    }

    normalizedC /= scalar(nStochasticFields);

    normalizedC.correctBoundaryConditions();


    hu *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        hu += SPDFhu[kk];
    }

    hu /= scalar(nStochasticFields);

    hu.correctBoundaryConditions();

    // total enthalpy

    h *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        h += SPDFh[kk];
    }

    h /= scalar(nStochasticFields);

    h.correctBoundaryConditions();

    // sensible enthalpy from total enthalpy

    volScalarField& Tthermo =  const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>("T"));

    scalarField TfromH(h.size());
    scalarField TfromHsFirst(h.size());
    forAll(TfromH, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Y, ns)
        {
            mixture += Y[ns][celli] * gasProperties[ns];
        }

        TfromH[celli] = mixture.THa(h[celli], p[celli], 1000.0);
        Tthermo[celli] = TfromH[celli];
        hs[celli] = mixture.Hs(p[celli], TfromH[celli]);
        TfromHsFirst[celli] = mixture.THs(hs[celli], p[celli], TfromH[celli]);

    }

    volScalarField::Boundary& hb = h.boundaryFieldRef();

    forAll(h.boundaryField(), patchi)
    {
        fvPatchScalarField& ph = hb[patchi];
        const fvPatchScalarField& pT = T.boundaryField()[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(Y, ns)
                {
                    mixture += Y[ns].boundaryField()[patchi][facei] * gasProperties[ns];
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    h.correctBoundaryConditions();

    volScalarField::Boundary& hsb = hs.boundaryFieldRef();

    forAll(hs.boundaryField(), patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            hsb[patchi][facei] = h.boundaryField()[patchi][facei];
        }
    }

    forAll(hs.boundaryField(), patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            forAll(Y, ns)
            {
                hsb[patchi][facei] -= Y[ns].boundaryField()[patchi][facei] * gasProperties[ns].Hf();
            }
        }
    }

    hs.correctBoundaryConditions();

    Info << "pre correct = " << max(T.internalField()) << ", pre correct TfromHS = " << min(T.internalField())  << endl;
    Info << "pre correct, maxhs = " << max(hs.internalField()) << ", pre correct minhs = " << min(hs.internalField()) << endl;

    thermo.correct();

    // unburnt total enthalpy

    forAll(Tu, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]*gasProperties[ns];
        }

        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
    }

    Tu.correctBoundaryConditions();

    volScalarField::Boundary& hub = hu.boundaryFieldRef();
    volScalarField::Boundary& Tub = Tu.boundaryFieldRef();

    forAll(hu.boundaryField(), patchi)
    {
        fvPatchScalarField& phu = hub[patchi];
        fvPatchScalarField& pTu = Tub[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        if (pTu.fixesValue())
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(Ytracers, ns)
                {
                    mixture += Ytracers[ns].boundaryField()[patchi][facei] * gasProperties[ns];
                }

                phu[facei] = mixture.Ha(pP[facei], pTu[facei]);

            }
        }
        else
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(Ytracers, ns)
                {
                    mixture += Ytracers[ns].boundaryField()[patchi][facei] * gasProperties[ns];
                }

                pTu[facei] = mixture.THa(phu[facei], pP[facei], pTu[facei]);

            }
        }
    }

    hu.correctBoundaryConditions();

    // mean Z

    SPDFZMean *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        SPDFZMean += SPDFZ[kk];
    }

    SPDFZMean /= scalar(nStochasticFields);
    SPDFZMean.correctBoundaryConditions();

    #ifdef _dualFuelDualTable

    SPDFZFuel1Mean *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        SPDFZFuel1Mean += SPDFZFuel1[kk];
    }

    SPDFZFuel1Mean /= scalar(nStochasticFields);
    SPDFZFuel1Mean.correctBoundaryConditions();

    SPDFZFuel2Mean *= 0.0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        SPDFZFuel2Mean += SPDFZFuel2[kk];
    }

    SPDFZFuel2Mean /= scalar(nStochasticFields);
    SPDFZFuel2Mean.correctBoundaryConditions();

    #endif

}
