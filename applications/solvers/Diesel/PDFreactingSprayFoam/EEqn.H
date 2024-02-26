/*

{

    Info << "max DpDt = " << max(DpDt).value() << ", min DpDt = " << max(DpDt).value() << ", integrated = " << fvc::domainIntegrate(DpDt).value() <<  endl;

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
          //: -dpdt
          : -DpDt
        )
      + thermophysicalTransport->divq(he)
     ==
        rho*(U&g)
    #ifdef _withSpray
      + parcels.Sh(he)
    #endif
      //+ radiation->Sh(thermo, he)
      + combustion->Qdot()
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
}

*/

Info<< "Update total enthalpy for output files " << endl;

{
    forAll(h, celli)
    {
        h[celli] = hs[celli];
        forAll(Y, ns)
        {
            h[celli] += Y[ns][celli] * gasProperties[ns].Hf();
        }
    }
    
    /*
    volScalarField::Boundary& hBoundary = h.boundaryFieldRef();
    volScalarField::Boundary& hsBoundary = hs.boundaryFieldRef();
    forAll(hBoundary, patchi)
    {
        forAll(hBoundary[patchi], facei)
        {
            hBoundary[patchi][facei] = hsBoundary[patchi][facei];
            forAll(Y, ns)
            {
                hBoundary[patchi][facei] += Y[ns].boundaryField()[patchi][facei] * gasProperties[ns].Hf();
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
    */

    //Pout << "max T = " << max(T).value() << ", min T = " << min(T).value() << endl;
    //Pout << "max Tfromh = " << max(Tfromh) << ", min Tfromh = " << min(Tfromh) << endl;
}


