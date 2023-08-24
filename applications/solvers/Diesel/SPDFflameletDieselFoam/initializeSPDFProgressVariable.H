for(label nf = 0; nf < nStochasticFields ; nf++)
{


    volScalarField& c0i = SPDFc0[nf];

    #ifdef _dualFuelDualTable
    c0i = flamelets.c0
    (
        runTime.deltaTValue(),SPDFZFuel1[nf],SPDFZFuel2[nf],SPDFZ[nf],Z2,SPDFc[nf],SPDFc2,ChiSt,SPDFTu[nf],p,ShSource
    );
    #else
    c0i = flamelets->c0
    (
        runTime.deltaTValue(),SPDFZ[nf],Z2,SPDFc[nf],SPDFc2,ChiSt,SPDFTu[nf],p,ShSource
    );
    #endif

    c0i.correctBoundaryConditions();

    volScalarField& cMaxi = SPDFcMax[nf];

    #ifdef _dualFuelDualTable
    cMaxi = flamelets.cMax
    (
        runTime.deltaTValue(),SPDFZFuel1[nf],SPDFZFuel2[nf],SPDFZ[nf],Z2,SPDFc[nf],SPDFc2,ChiSt,SPDFTu[nf],p,ShSource
    );
    #else
    cMaxi = flamelets->cMax
    (
        runTime.deltaTValue(),SPDFZ[nf],Z2,SPDFc[nf],SPDFc2,ChiSt,SPDFTu[nf],p,ShSource
    );
    #endif

    Info << "INIT max c = " << max(SPDFc[nf]).value() << ", max c0 = " << max(c0i).value() << ", max cMax = " << max(cMaxi).value()
        << ", min c = " << min(SPDFc[nf]).value() << ", min c0 = " << min(c0i).value() << ", min cMax = " << min(cMaxi).value() << endl;


#   include "updateSPDFComposition.H"

}

/*
{
    thermo.correct();

    Info << "POST, max T = " << max(thermo.T()).value() << ", min T = " << min(thermo.T()).value() << endl;

    scalar minrhou = min(rhou.internalField()).value();
    scalar maxrhou = max(rhou.internalField()).value();
    scalar minhu = min(hu.internalField()).value();
    scalar maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    Info << "update rhou, max p = " << max(p).value() << ", min p = " << min(p).value() << ", max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;
    forAll(Ytracers, kk)
    {
        Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
    }

    Info << "cells" << endl;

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
            mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);

    }

    Info << "boundary" << endl;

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
                mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
            }

            rhouBoundary[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);

        }

    }

    rhou.correctBoundaryConditions();

    Info << "rhou max = " << max(rhou).value() << ", rhou min = " << min(rhou).value() << endl;
    Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
    Info << "Pre hu Eqn = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;

    Info << "dpdt source min = " << max(rho/rhou*DpDt).value() << ", dpdt source max = " << min(rho/rhou*DpDt).value() << endl;

    minrhou = min(rhou.internalField()).value();
    maxrhou = max(rhou.internalField()).value();
    minhu = min(hu.internalField()).value();
    maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    Info << "pre Tu internalField" << endl;

    forAll(Tu, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size(), 0.0);
        forAll(Yunb, kk)
        {
            if(Ytracers[kk][celli] > SMALL)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }
        }
        Yunb /= sum(Yunb);

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
        }

//        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
        Tu[celli] = mixture.THa(hu[celli], p[celli], 1000.0);
        hu[celli] = mixture.Ha(p[celli], Tu[celli]);

    }

    Info << "pre Tu correctBoundaryConditions()" << endl;

//    Tu.correctBoundaryConditions();

    Info << "pre Tu boundaryField()" << endl;
    volScalarField::Boundary& TuBoundary = Tu.boundaryFieldRef();
    forAll(hu.boundaryField(), patchi)
    {
        const fvPatchScalarField& phu = hu.boundaryField()[patchi];
        const fvPatchScalarField& pTu = Tu.boundaryField()[patchi];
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
                        Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, ns)
                {
                    mixture += Yunb[ns] * gasProperties[ns]; /// gasProperties[ns].W() * gasProperties[ns];
                }

                huBoundary[patchi][facei] = mixture.Ha(pP[facei], 1000.0);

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
                    if( Ytracers[kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, ns)
                {
                    mixture += Yunb[ns] * gasProperties[ns];/// gasProperties[ns].W() * gasProperties[ns];
                }

                TuBoundary[patchi][facei] = mixture.THa(phu[facei], pP[facei], 1000.0);

            }
        }
    }

    Info << "post Tu boundaryField()" << endl;

    hu.correctBoundaryConditions();

    Pout << "Processor, max TU = " << max(Tu.internalField()) << ", min TU = " << min(Tu.internalField()) << endl;
    Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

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
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);

    }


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
            }

            rhouBoundary[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);

        }

    }

    rhou.correctBoundaryConditions();

    Info << "max rhou = " << max(rhou.internalField()) << ", min rhou = " << min(rhou.internalField()) << endl;
    Info << "max rho = " << max(rho.internalField()) << ", min rho = " << min(rho.internalField()) << endl;

    forAll(tuCut, celli)
    {
        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    minrhou = min(rhou.internalField()).value();
    maxrhou = max(rhou.internalField()).value();
    minhu = min(hu.internalField()).value();
    maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

}
*/
