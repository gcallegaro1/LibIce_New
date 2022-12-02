    volScalarField c0
    (
        IOobject
        (
            "c0",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName

    );
    fields.add(c0);

    c0 = flamelets.c0
    (
//         runTime.deltaTValue(),Z,Z2,c,c2,ChiSt,Tu,p,ShSource
//         runTime.deltaTValue(),ZFuel1,ZFuel2,Z,Z2,c,c2,ChiSt,Tu,p,ShSource
        runTime.deltaTValue(),ZFuel1,ZFuel2,ZFuel3,Z,Z2,c,c2,ChiSt,Tu,p,ShSource
    );

    c0.correctBoundaryConditions();

    cMax = flamelets.cMax
    (
//         runTime.deltaTValue(),Z,Z2,c,c2,ChiSt,Tu,p,ShSource
//         runTime.deltaTValue(),ZFuel1,ZFuel2,Z,Z2,c,c2,ChiSt,Tu,p,ShSource
        runTime.deltaTValue(),ZFuel1,ZFuel2,ZFuel3,Z,Z2,c,c2,ChiSt,Tu,p,ShSource
    );

    Info << "INIT max c = " << max(c).value() << ", max c0 = " << max(c0).value() << ", max cMax = " << max(cMax).value()
        << ", min c = " << min(c).value() << ", min c0 = " << min(c0).value() << ", min cMax = " << min(cMax).value() << endl;

    volScalarField normalizedC
    (
        IOobject
        (
            "normalizedC",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Info << "normalizedC max after READ " << max(normalizedC).value() << endl;
    Info << "normalizedC min after READ" << min(normalizedC).value() << endl;

    volScalarField cForRR
    (
        IOobject
        (
            "cForRR",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        c
    );
    
    fields.add(cForRR);
    
    volScalarField normalizedCForRR
    (
        IOobject
        (
            "normalizedCForRR",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        normalizedC
    );


    forAll(Y, i)
    {
        Info << Y[i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
    }

    Info << "PRE, max T = " << max(thermo.T()).value() << ", min T = " << min(thermo.T()).value() << endl;

        volScalarField tuCut
    (
        IOobject
        (
            "tuCut",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Tu
    );
    
#   include "updateComposition.H"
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
            mixture += Yunb[ns] * gasProperties[ns]; //gasProperties[ns].W()*gasProperties[ns];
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
    
    Info << "Tmin = " << flamelets.tMinForLibrary() << endl;

    forAll(tuCut, celli)
    {
        tuCut[celli] = max(Tu[celli], flamelets.tMinForLibrary());
    }

    minrhou = min(rhou.internalField()).value();
    maxrhou = max(rhou.internalField()).value();
    minhu = min(hu.internalField()).value();
    maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());


