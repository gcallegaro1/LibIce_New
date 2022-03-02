{

    Info << "Entering h equation" << endl;

    Info << "pre h: max = " << max(h).value() << ", min = " << min(h).value() << endl;

/*    
    volScalarField alphaEffCheck = turbulence->alphaEff()();
    
    forAll(alphaEffCheck.boundaryField(), patchi)
    {
        Info << "Patch is : " << mesh.boundary()[patchi].name() 
            << ", max alphaEff = " << max(alphaEffCheck.boundaryField()[patchi])
            << ", min alphaEff = " << min(alphaEffCheck.boundaryField()[patchi]) << endl;
    }

    Pout << "max alphaEffCheck = " << max(alphaEffCheck.internalField()) << endl;        
*/
    
    
    fvScalarMatrix hEqn
    (
        fvm::ddt(rho, h)
      + mvConvection->fvmDiv(phi, h)
     // - fvm::laplacian(thermophysicalTransport->alphaEff(), h) // alphaEff = mu_t / Pr
      + thermophysicalTransport->divq(h)
     ==
       DpDt
     + parcels.STotEnthalpy()
    );

    //Pout << "post h: max = " << max(h).value() << ", min = " << min(h).value() << endl;
    
    
    //Pout << "total enthalpy source term: max = " << max(parcels.STotEnthalpy()).value() << ", min = " << min(parcels.STotEnthalpy()).value() << endl;
    
    //Pout << "sensible enthalpy source term: max = " << max(parcels.Sh()).value() << ", min = " << min(parcels.Sh()).value() << endl;

    hEqn.relax();
    hEqn.solve();


   volScalarField& Tthermo =  const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>("T"));


    scalarField TfromH(h.size());
    scalarField TfromHsFirst(h.size());
    forAll(TfromH, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];


        scalarField Ymix(Y.size(), 0.0);
        forAll(Ymix, kk)
        {
            if(Y[kk][celli] > SMALL)
            {
                Ymix[kk] = Y[kk][celli];
            }
        }
        Ymix /= sum(Ymix);

        forAll(Ymix, ns)
        {
            mixture += Ymix[ns] * gasProperties[ns];
        }


        TfromH[celli] = mixture.THa(h[celli], p[celli], 1000.0);
        Tthermo[celli] = TfromH[celli];
        hs[celli] = mixture.Hs(p[celli], TfromH[celli]);
        TfromHsFirst[celli] = mixture.THs(hs[celli], p[celli], 1000.0);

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

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Ymix(Y.size(), 0.0);
                
                forAll(Ymix, kk)
                {
                    if(Y[kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Ymix[kk] = Y[kk].boundaryField()[patchi][facei];
                    }
                }
                Ymix /= sum(Ymix);

                forAll(Ymix, ns)
                {
                    mixture += Ymix[ns] * gasProperties[ns]; 
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    h.correctBoundaryConditions();


    forAll(hs, celli)
    {
        hs[celli] = h[celli];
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

    Info << "pre correct = " << max(T.internalField()) << ", pre correct TfromHS = " << min(T.internalField())  << endl;
    Info << "pre correct, maxhs = " << max(hs.internalField()) << ", pre correct minhs = " << min(hs.internalField()) << endl;

    thermo.correct();

    
// CORRECT H again after thermo->correct()    



    forAll(h, celli)
    {
        h[celli] = hs[celli];
        forAll(Y, ns)
        {
            scalar Hf =  gasProperties[ns].Hf();
            h[celli] += Y[ns][celli] * Hf;
        }
    }
    
    forAll(h.boundaryField(), patchi)
    {
        forAll(h.boundaryField()[patchi], facei)
        {
            hb[patchi][facei] = hs.boundaryField()[patchi][facei];
            forAll(Y, ns)
            {
                scalar Hf =  gasProperties[ns].Hf();
                hb[patchi][facei] += Y[ns].boundaryField()[patchi][facei] * Hf;
            }
        }
    }
    
   


    forAll(h.boundaryField(), patchi)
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
                    mixture += Y[ns].boundaryField()[patchi][facei] * gasProperties[ns] ;
                }

                hb[patchi][facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    h.correctBoundaryConditions();


  

    Info << "post correct, maxhs = " << max(hs.internalField()) << ", post correct minhs = " << min(hs.internalField()) << endl;
    Info << "post correct TfromHS = " << max(T.internalField()) << ", post correct TfromHS = " << min(T.internalField())  << endl;
   
        volScalarField evapForRoHR
        (
            IOobject
            (
                "evapForRoHR",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        evapForRoHR.ref() = parcels.Sh()();
        
    
    //outRoHR = fvc::ddt(rho, hs) + mvConvection->fvcDiv(phi, hs) - fvc::laplacian(thermophysicalTransport->alphaEff(), hs) - DpDt - evapForRoHR;

}

