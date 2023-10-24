
    Info << "updating composition for field " << nf << endl;

    //tmp<volScalarField> tTuMax(new volScalarField("TuMax", SPDFTu[nf]));
    //tmp<volScalarField> tpCut(new volScalarField("pCut", p));

    //volScalarField& TuMax = tTuMax.ref();
    //volScalarField& pCut = tpCut.ref();

    #ifdef _dualFuelDualTable
    //Info << "Computing cMax" << endl;
    SPDFcMax[nf] = flamelets.cMax
    (
        runTime.deltaTValue(),
        SPDFZFuel1[nf],
        SPDFZFuel2[nf],
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        cZ2ForC*segC2,
        ChiSt,
        SPDFTu[nf],
        p,
        ShSource
    );

    //Info << "Computing c0" << endl;
    SPDFc0[nf] = flamelets.c0
    (
        runTime.deltaTValue(),
        SPDFZFuel1[nf],
        SPDFZFuel2[nf],
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        cZ2ForC*segC2,
        ChiSt,
        SPDFTu[nf],
        p,
        ShSource
    );
    #else
    //Info << "Computing cMax" << endl;
    SPDFcMax[nf] = flamelets->cMax
    (
        runTime.deltaTValue(),
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        cZ2ForC*segC2,
        ChiSt,
        SPDFTu[nf],
        p,
        ShSource
    );

    //Info << "Computing c0" << endl;
    SPDFc0[nf] = flamelets->c0
    (
        runTime.deltaTValue(),
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        cZ2ForC*segC2,
        ChiSt,
        SPDFTu[nf],
        p,
        ShSource
    );
    #endif
    //Info << "Computing normalizedC, internalField" << endl;


    //Info << "Computing normalizedC, internalField" << endl;
    forAll(SPDFc[nf], celli)
    {
        SPDFnormalizedC[nf][celli] =
        max
        (
            0,
            (
                min
                (
                    SPDFc[nf][celli],
                    SPDFcMax[nf][celli]-SPDFc0[nf][celli]
                )
            )
            /
            (
                max
                (
                    SMALL,
                    SPDFcMax[nf][celli]-SPDFc0[nf][celli]
                )
            )
        );
        //normalizedC[celli] = max(0, min(1.0, normalizedC[celli]));
    }

    //Info << "Computing normalizedC, boundaryField" << endl;

    volScalarField::Boundary& normalizedCBoundary = SPDFnormalizedC[nf].boundaryFieldRef();

    forAll(SPDFc[nf].boundaryField(), patchi)
    {
        forAll(SPDFc[nf].boundaryField()[patchi], facei)
        {

            normalizedCBoundary[patchi][facei] =
            max
            (
                0,
                (
                    min
                    (
                        SPDFc[nf].boundaryField()[patchi][facei],
                        SPDFcMax[nf].boundaryField()[patchi][facei]-SPDFc0[nf].boundaryField()[patchi][facei]
                    )
                )
                /
                (
                    max
                    (
                        SMALL,
                        SPDFcMax[nf].boundaryField()[patchi][facei]-SPDFc0[nf].boundaryField()[patchi][facei]
                    )
                )
            );

        }
    }

    SPDFnormalizedC[nf].correctBoundaryConditions();

    //Info << "max normalized c = " << max(normalizedC).value() << ", min normalized c = " << min(normalizedC).value() << endl;

    volScalarField::Boundary& cBoundary = SPDFc[nf].boundaryFieldRef();
    if(updateCAfterNormalization)
    {

        forAll(SPDFc[nf],celli)
        {
            SPDFc[nf][celli] = SPDFnormalizedC[nf][celli]*(SPDFcMax[nf][celli] - SPDFc0[nf][celli]);
        }

        forAll(SPDFc[nf].boundaryField(), patchi)
        {
            forAll(SPDFc[nf].boundaryField()[patchi], facei)
            {
                cBoundary[patchi][facei] = SPDFnormalizedC[nf].boundaryField()[patchi][facei]*(SPDFcMax[nf].boundaryField()[patchi][facei] - SPDFc0[nf].boundaryField()[patchi][facei]);
            }
        }

    }

    SPDFc[nf].correctBoundaryConditions();

    //Info << "Updating composition" << endl;

    #ifdef _dualFuelDualTable
    flamelets.updateComposition
    (
        SPDFZFuel1[nf],
        SPDFZFuel2[nf],
        SPDFY[nf],
        SPDFYoutput[nf],
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        segC2,
        ChiSt,
        SPDFTu[nf],
        p
    );
    #else
    flamelets->updateComposition
    (
        SPDFY[nf],
        SPDFYoutput[nf],
        SPDFZ[nf],
        segZ2,
        SPDFnormalizedC[nf],
        segC2,
        ChiSt,
        SPDFTu[nf],
        p
    );
    #endif

    //Info << "Updating composition end" << endl;

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = SPDFY[nf][i];

            //Yi.correctBoundaryConditions();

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

        SPDFY[nf][inertIndex] = scalar(1) - Yt;
        SPDFY[nf][inertIndex].max(0.0);
        SPDFY[nf][inertIndex].correctBoundaryConditions();
    }

    /*
    forAll(SPDFY[nf], i)
    {
        Info << SPDFY[nf][i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
    }
    */



    #ifdef _dualFuelDualTable
    if(!flamelets.assumeMixingLine())
    #else
    if(!flamelets->assumeMixingLine())
    #endif
    {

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

        #ifdef _dualFuelDualTable
        flamelets.updateComposition
        (
            SPDFZFuel1[nf],
            SPDFZFuel2[nf],
            SPDFYtracers[nf],
            Yout,
            SPDFZ[nf],
            segZ2,
            noC,
            segC2,
            ChiSt,
            SPDFTu[nf],
            p
        );
        #else
        flamelets->updateComposition
        (
            SPDFYtracers[nf],
            Yout,
            SPDFZ[nf],
            segZ2,
            noC,
            segC2,
            ChiSt,
            SPDFTu[nf],
            p
        );
        #endif
    }
    else
    {

        // do nothing, no need to update composition for Z=0

        /*
        #ifdef _dualFuelDualTable
        flamelets.updateComposition
        (
            0.0*Z,
            0.0*Z,
            SPDFYtracers[nf],
            Yout,
            0.0*Z,
            0.0*segZ2,
            noC,
            0.0*segC2,
            ChiSt,
            SPDFTu[nf],
            p
        );
        #else
        flamelets->updateComposition
        (
            SPDFYtracers[nf],
            Yout,
            0.0*Z,
            0.0*segZ2,
            noC,
            0.0*segC2,
            ChiSt,
            SPDFTu[nf],
            p
        );
        #endif
        */
    }

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = SPDFYtracers[nf][i];

            //Yi.correctBoundaryConditions();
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

        SPDFYtracers[nf][inertIndex] = scalar(1) - Yt;
        SPDFYtracers[nf][inertIndex].max(0.0);
        SPDFYtracers[nf][inertIndex].correctBoundaryConditions();
    }

