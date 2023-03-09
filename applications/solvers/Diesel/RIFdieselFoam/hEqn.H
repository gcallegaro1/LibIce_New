{

    Info << "max DpDt = " << max(DpDt).value() << ", min DpDt = " << max(DpDt).value() << ", integrated = " << fvc::domainIntegrate(DpDt).value() <<  endl;

    Info << "Entering h equation" << endl;

    forAll(Y, ns)
    {
        Info << "Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
    }

    Info << "PRE solve h, max = " << max(h.internalField()).value() << ", min h = " << min(h.internalField()).value() << endl;

    //volScalarField alphaEff = thermophysicalTransport->alphaEff();
    //alphaEff.correctBoundaryConditions(); 

    fvScalarMatrix hEqn
    (
        fvm::ddt(rho, h)
      + mvConvection->fvmDiv(phi, h)
      + thermophysicalTransport->divq(h)
      //- fvm::laplacian(alphaEff,h)
     ==
       DpDt
       //dpdt
     + parcels.STotEnthalpy()
    );

    if(solveStagnationEnthalpy)
    {
        hEqn += (fvc::ddt(rho, K) + fvc::div(phi, K));
    }

    hEqn.solve();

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

    //hs.internalField() = h.internalField();
    forAll(hs, celli)
    {
        hs[celli] = h[celli];
    }

    forAll(hs, celli)
    {
        forAll(Y, ns)
        {
            hs[celli] -= Y[ns][celli] * gasProperties[ns].Hf();
        }
    }

    volScalarField::Boundary& hsb = hs.boundaryFieldRef();

    forAll(hsb, patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            hsb[patchi][facei] = h.boundaryField()[patchi][facei];
        }
    }

    forAll(hsb, patchi)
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

    //Info << "pre correct = " << max(T.internalField()) << ", pre correct TfromHS = " << min(T.internalField())  << endl;
    //Info << "pre correct, maxhs = " << max(hs.internalField()) << ", pre correct minhs = " << min(hs.internalField()) << endl;

    //if(Pstream::parRun() || debugRIF)
    //{
    //    Pout << "pre correct = " << max(T.internalField()) << ", pre correct TfromHS = " << min(T.internalField())  << endl;
    //    Pout << "pre correct, maxhs = " << max(hs.internalField()) << ", pre correct minhs = " << min(hs.internalField()) << endl;
    //}

    thermo.correct();

    //Info << "post correct, maxhs = " << max(hs.internalField()) << ", post correct minhs = " << min(hs.internalField()) << endl;
    //Info << "post correct TfromHS = " << max(T.internalField()) << ", post correct TfromHS = " << min(T.internalField())  << endl;

    //if(Pstream::parRun() || debugRIF)
    //{
    //    Pout << "post correct, maxhs = " << max(hs.internalField()) << ", post correct minhs = " << min(hs.internalField()) << endl;
    //    Pout << "post correct TfromHS = " << max(T.internalField()) << ", post correct TfromHS = " << min(T.internalField())  << endl;
    //}



}

