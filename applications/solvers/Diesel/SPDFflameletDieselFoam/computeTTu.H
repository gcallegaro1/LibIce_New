    volScalarField& hui = SPDFhu[nf];

    scalarField TfromH(hi.size());


    forAll(TfromH, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Y, jj)
        {
            mixture += SPDFY[nf][jj][celli] * gasProperties[jj];
        }

        TfromH[celli] = mixture.THa(hi[celli], p[celli], 1000.0);
        Tthermo[celli] = TfromH[celli];
        hi[celli] = mixture.Ha(p[celli], TfromH[celli]);

    }

    volScalarField::Boundary& hib = hi.boundaryFieldRef();

    forAll(hi.boundaryField(), patchi)
    {
        fvPatchScalarField& ph = hib[patchi];
        const fvPatchScalarField& pT = Tthermo.boundaryField()[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(SPDFY[nf], jj)
                {
                    mixture += SPDFY[nf][jj].boundaryField()[patchi][facei] * gasProperties[jj];
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    hi.correctBoundaryConditions();

    forAll(SPDFTu[nf], celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size(), 0.0);
        forAll(Yunb, kk)
        {
            //if(Ytracers[kk][celli] > SMALL)
            {
                Yunb[kk] = SPDFYtracers[nf][kk][celli];
            }
        }
        //Yunb /= sum(Yunb);

        forAll(Yunb, nf)
        {
            mixture += Yunb[nf] * gasProperties[nf]; ///gasProperties[nf].W()*gasProperties[nf];
        }

//        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
        SPDFTu[nf][celli] = mixture.THa(hu[celli], p[celli], 1000.0);
        SPDFhu[nf][celli] = mixture.Ha(p[celli], Tu[celli]);

    }

    //Info << "pre Tu correctBoundaryConditions()" << endl;

//    Tu.correctBoundaryConditions();

    //Info << "pre Tu boundaryField()" << endl;
    volScalarField::Boundary& hub = SPDFhu[nf].boundaryFieldRef();
    volScalarField::Boundary& Tub = SPDFTu[nf].boundaryFieldRef();

    forAll(hu.boundaryField(), patchi)
    {
        const fvPatchScalarField& pTu = SPDFTu[nf].boundaryField()[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        if (pTu.fixesValue())
        {
            forAll(pTu, facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size(), 0.0);
                forAll(Yunb, kk)
                {
                    if( Ytracers[kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Yunb[kk] = SPDFYtracers[nf][kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, nf)
                {
                    mixture += Yunb[nf] * gasProperties[nf]; /// gasProperties[nf].W() * gasProperties[nf];
                }

                hub[patchi][facei] = mixture.Ha(pP[facei], pTu[facei]);

            }
        }
        else
        {
            forAll(pTu, facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size(), 0.0);
                forAll(Yunb, kk)
                {
                    if( SPDFYtracers[nf][kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Yunb[kk] = SPDFYtracers[nf][kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, nf)
                {
                    mixture += Yunb[nf] * gasProperties[nf]; /// gasProperties[nf].W() * gasProperties[nf];
                }

                Tub[patchi][facei] = mixture.THa(hub[patchi][facei], pP[facei], 1000.0);

            }
        }
    }

    //Info << "post Tu boundaryField()" << endl;

    hui.correctBoundaryConditions();

    /*
    forAll(SPDFTu[nf], celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = SPDFYtracers[nf][kk][celli];
        }

        forAll(Yunb, kk)
        {
            mixture += Yunb[kk]*gasProperties[kk];
        }

        SPDFTu[nf][celli] = mixture.THa(hui[celli], p[celli], SPDFTui[celli]);
    }

    SPDFTui.correctBoundaryConditions();

    volScalarField::Boundary& huib = hui.boundaryFieldRef();
    volScalarField::Boundary& Tuib = SPDFTu[nf].boundaryFieldRef();

    forAll(hui.boundaryField(), patchi)
    {
        fvPatchScalarField& phu = huib[patchi];
        fvPatchScalarField& pTu = Tuib[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        if (pTu.fixesValue())
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(SPDFYtracers[nf], kk)
                {
                    mixture += SPDFYtracers[nf][kk].boundaryField()[patchi][facei] / gasProperties[kk].W() * gasProperties[kk];
                }

                phu[facei] = mixture.Ha(pP[facei], pTu[facei]);

            }
        }
        else
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];
                forAll(SPDFYtracers[nf], kk)
                {
                    mixture += SPDFYtracers[nf][kk].boundaryField()[patchi][facei] / gasProperties[kk].W() * gasProperties[kk];
                }

                pTu[facei] = mixture.THa(phu[facei], pP[facei], pTu[facei]);

            }
        }
    }

    hui.correctBoundaryConditions();
    */

    Info << "Field " << nf << ", T max = " << max(SPDFT[nf]).value() << ", T min = " << min(SPDFT[nf]).value() << endl;
    Info << "Field " << nf << ", Tu max = " << max(SPDFTu[nf]).value() << ", Tu min = " << min(SPDFTu[nf]).value() << endl;    
