
    Info << "Y = " << Y[0].size() << ", Youtput = " << Youtput[0].size()
            << ", Z = " << Z.size() << ", segZ2 = " << segZ2.size()
            << ", c = " << c.size() << ", segC2 = " << segC2.size()
            << ", cMax = " << cMax.size() << ", c0 = " << c0.size()
            << ", Chi = " << Chi.size() << ", Tu = " << Tu.size()
            << ", p = " << p.size() << endl;


    //volScalarField cCut = c;

    forAll(tuCut, celli)
    {
//        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    tmp<volScalarField> tTuMax(new volScalarField("TuMax", Tu));
    tmp<volScalarField> tpCut(new volScalarField("pCut", p));

    volScalarField& TuMax = tTuMax.ref();
    volScalarField& pCut = tpCut.ref();


    Info << "Computing cMax" << endl;
    cMax = flamelets->cMax
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        cZ2ForC*segC2,
        Chi,
        tuCut,
        pCut,
        ShSource
    );

    Info << "Computing c0" << endl;
    c0 = flamelets->c0
    (
        runTime.deltaTValue(),
        Z,
        cZ2ForC*segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        p,
        ShSource
    );

    //Info << "c0, max = " << max(c0).value() << ", c0 min = " << min(c0) << endl;

    
    /*
    Info << "Computing normalizedCForRR, internalField" << endl;

    forAll(rho, celli)
    {
        if
        (
            Z[celli] > flamelets->ZMaxForLibrary()
            ||
            Z[celli] < flamelets->ZMinForLibrary()
        )
        {
            cForRR[celli] = 0.0;
            normalizedCForRR[celli] = 0.0;
        }
        else
        {
            cForRR[celli] = min(cForRR[celli], cMax[celli] - c0[celli]);
            normalizedCForRR[celli] = max(0, min(1.0, cForRR[celli]/(max(SMALL, cMax[celli] - c0[celli]))));
        }
    }


    Info << "Computing normalizedCForRR, boundaryField" << endl;
    volScalarField::Boundary& normalizedCForRRBoundary = normalizedCForRR.boundaryFieldRef();

    forAll(cForRR.boundaryField(), patchi)
    {
        forAll(cForRR.boundaryField()[patchi], facei)
        {

            if
            (
                Z.boundaryField()[patchi][facei] > flamelets->ZMaxForLibrary()
                ||
                Z.boundaryField()[patchi][facei] < flamelets->ZMinForLibrary()
            )
            {
                normalizedCForRRBoundary[patchi][facei] = 0.0;
            }
            else
            {
                normalizedCForRRBoundary[patchi][facei] = max(0,(cForRR.boundaryField()[patchi][facei])/(max(SMALL, cMax.boundaryField()[patchi][facei]-c0.boundaryField()[patchi][facei])));
            }

            normalizedCForRRBoundary[patchi][facei] = max(0, min(1.0, normalizedC.boundaryField()[patchi][facei]));
        }
    }

    normalizedCForRR.correctBoundaryConditions();

    if(updateCAfterNormalization)
    {

        Info << "Computing cForRR, internalField" << endl;

        forAll(cForRR,celli)
        {
            cForRR[celli] = normalizedCForRR[celli]*(cMax[celli] - c0[celli]);
        }

        Info << "Computing cForRR, boundaryField" << endl;
        volScalarField::Boundary& cForRRBoundary = cForRR.boundaryFieldRef();
        forAll(cForRR.boundaryField(), patchi)
        {
            forAll(cForRR.boundaryField()[patchi], facei)
            {
                if(Z.boundaryField()[patchi][facei] > zMinForPv)
                {
                    cForRRBoundary[patchi][facei] = normalizedCForRR.boundaryField()[patchi][facei]*(cMax.boundaryField()[patchi][facei] - c0.boundaryField()[patchi][facei]);
                }
                else
                {
                    cForRRBoundary[patchi][facei] = 0.0;
                }
            }
        }

        cForRR.correctBoundaryConditions();

    }
    */

    Info << "Computing normalizedC, internalField" << endl;

/*
    forAll(c, celli)
    {
        c[celli] = min(c[celli], cMax[celli]-c0[celli]);
    }
*/

    //Info << "Computing normalizedC, internalField" << endl;
    forAll(c, celli)
    {
        if(Z[celli] > zMinForPv)
        {
            normalizedC[celli] =
            max
            (
                0,
                (
                    min
                    (
                        c[celli],
                        cMax[celli]-c0[celli]
                    )
                )
                /
                (
                    max
                    (
                        SMALL,
                        cMax[celli]-c0[celli]
                    )
                )
            );
        }
        else
        {
            normalizedC[celli] = 0.0;
        }
        //normalizedC[celli] = max(0, min(1.0, normalizedC[celli]));
    }

    Info << "Computing normalizedC, boundaryField" << endl;

    volScalarField::Boundary& normalizedCBoundary = normalizedC.boundaryFieldRef();

    forAll(c.boundaryField(), patchi)
    {
        forAll(c.boundaryField()[patchi], facei)
        {

            if(Z.boundaryField()[patchi][facei] > zMinForPv)
            {

                normalizedCBoundary[patchi][facei] =
                max
                (
                    0,
                    (
                        min
                        (
                            c.boundaryField()[patchi][facei],
                            cMax.boundaryField()[patchi][facei]-c0.boundaryField()[patchi][facei]
                        )
                    )
                    /
                    (
                        max
                        (
                            SMALL,
                            cMax.boundaryField()[patchi][facei]-c0.boundaryField()[patchi][facei]
                        )
                    )
                );

            }
            else
            {
                normalizedCBoundary[patchi][facei] = 0.0;
            }

            //normalizedC.boundaryField()[patchi][facei] = max(0, min(1.0, normalizedC.boundaryField()[patchi][facei]));
        }
    }

    normalizedC.correctBoundaryConditions();

    Info << "max normalized c = " << max(normalizedC).value() << ", min normalized c = " << min(normalizedC).value() << endl;

    volScalarField::Boundary& cBoundary = c.boundaryFieldRef();
    if(updateCAfterNormalization)
    {

        forAll(c,celli)
        {
            c[celli] = normalizedC[celli]*(cMax[celli] - c0[celli]);
        }

        forAll(c.boundaryField(), patchi)
        {
            forAll(c.boundaryField()[patchi], facei)
            {
                if(Z.boundaryField()[patchi][facei] > zMinForPv)
                {
                    cBoundary[patchi][facei] = normalizedC.boundaryField()[patchi][facei]*(cMax.boundaryField()[patchi][facei] - c0.boundaryField()[patchi][facei]);
                }
                else
                {
                    cBoundary[patchi][facei] = 0.0;
                }
            }
        }

    }

    c.correctBoundaryConditions();

    Info << "Updating composition" << endl;

    flamelets->updateComposition
    (
        Y,
        Youtput,
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        p
    );
    
    Info << "Updating composition end" << endl;
    
    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = Y[i];

            /*
            forAll(Yi, celli)
            {
                if(Yi[celli] < minYForComposition)
                {
                    Yi[celli] = 0.0;
                }
            }
            */

            Yi.correctBoundaryConditions();

            if (Y[i].name() != inertSpecie)
            {
                Yi.max(0.0);
                Yt += Yi;
            }
            else
            {
                inertIndex = i;
            }
        }

        Y[inertIndex] = scalar(1) - Yt;
        Y[inertIndex].max(0.0);
    }

    forAll(Y, i)
    {
        Info << Y[i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
    }


    tmp<volScalarField> tnoC
    (
        new volScalarField
        (
            IOobject
            (
                "zeroPv",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            0.0 * c
        )
    );

    volScalarField& noC = tnoC.ref();


    PtrList<volScalarField> Yout(0);

    if(!flamelets->assumeMixingLine())
    {
        flamelets->updateComposition
        (
            Ytracers,
            Yout,
            Z,
            segZ2,
            noC,
            segC2,
            Chi,
            tuCut,
            p
        );
    }
    else
    {
        flamelets->updateComposition
        (
            Ytracers,
            Yout,
            0.0*Z,
            0.0*segZ2,
            noC,
            0.0*segC2,
            Chi,
            tuCut,
            p
        );
    }

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = Ytracers[i];

            /*
            forAll(Yi, celli)
            {
                if(Yi[celli] < minYForComposition)
                {
                    Yi[celli] = 0.0;
                }
            }
            */

            Yi.correctBoundaryConditions();
            if (Y[i].name() != inertSpecie)
            {
                Yi.max(0.0);
                Yt += Yi;
            }
            else
            {
                inertIndex = i;
            }
        }

        Ytracers[inertIndex] = scalar(1) - Yt;
        Ytracers[inertIndex].max(0.0);
    }

