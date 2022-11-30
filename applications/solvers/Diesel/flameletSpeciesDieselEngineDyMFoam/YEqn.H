
    Info << "Y = " << Y[0].size() << ", Youtput = " << Youtput[0].size()
            << ", Z = " << Z.size() << ", segZ2 = " << segZ2.size()
            << ", c = " << c.size() << ", segC2 = " << segC2.size()
            << ", Chi = " << Chi.size() << ", Tu = " << Tu.size()
            << ", p = " << p.size() << endl;


    volScalarField cCut = c;

    forAll(tuCut, celli)
    {
//        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    volScalarField TuMax("TuMax", Tu);
    volScalarField pCut("pCut", p);

    Info << "Computing cMax" << endl;
    cMax = flamelets->cMax
    (
        runTime.deltaTValue(),
        Z,
        cZ2ForC*segZ2,
        normalizedC,
        segC2,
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


    Info << "Computing normalizedCForRR, internalField" << endl;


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

    volScalarField::Boundary& bnormalizedC = normalizedC.boundaryFieldRef();
    //volScalarField::Boundary& bc = normalizedC.boundaryFieldRef();
    //volScalarField::Boundary& bnormalizedC = normalizedC.boundaryFieldRef();

    Info << "Computing normalizedC, boundaryField" << endl;
    forAll(c.boundaryField(), patchi)
    {
        forAll(c.boundaryField()[patchi], facei)
        {

            if(Z.boundaryField()[patchi][facei] > zMinForPv)
            {

                bnormalizedC[patchi][facei] =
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
                bnormalizedC[patchi][facei] = 0.0;
            }

            //normalizedC.boundaryField()[patchi][facei] = max(0, min(1.0, normalizedC.boundaryField()[patchi][facei]));
        }
    }

    normalizedC.correctBoundaryConditions();

    Info << "max normalized c = " << max(normalizedC).value() << ", min normalized c = " << min(normalizedC).value() << endl;

    volScalarField::Boundary& bc = c.boundaryFieldRef();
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
                    bc[patchi][facei] = normalizedC.boundaryField()[patchi][facei]*(cMax.boundaryField()[patchi][facei] - c0.boundaryField()[patchi][facei]);
                }
                else
                {
                    bc[patchi][facei] = 0.0;
                }
            }
        }

    }

    c.correctBoundaryConditions();

    /*
    Info << "Updating composition" << endl;

    flamelets->updateComposition
    (
        YtmpTab,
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
            volScalarField& Ytmpi = YtmpTab[i];

            Ytmpi.correctBoundaryConditions();

            if (Y[i].name() != inertSpecie)
            {
                Ytmpi.max(0.0);
                Yt += Ytmpi;
            }
            else
            {
                inertIndex = i;
            }
        }

        Pout << "Inert index = " << inertIndex << endl;

        YtmpTab[inertIndex] = scalar(1) - Yt;
        YtmpTab[inertIndex].max(0.0);
    }

    forAll(YtmpTab, i)
    {
        Info << YtmpTab[i].name() << ", max = " << max(YtmpTab[i]).value() << ", min = " << min(YtmpTab[i]).value() << endl;
    }

    */
    
    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            if (Y[i].name() != inertSpecie)
            {
                volScalarField& Yi = Y[i];

                
                solve
                (
                    fvm::ddt(rho, Yi)
                  + mvConvection->fvmDiv(phi, Yi)
                  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Yi)
                  ==
                    RRi[i]
                    #ifdef _withSpray
                  //+  parcels.SYi(i, Yi) // evaporation is implicitly included in RRi
                    #endif
                    ,
                    "Yi"
                );
                

                /*
                fvScalarMatrix YEqn
                (
                    fvm::ddt(rho, Yi)
                  + mvConvection->fvmDiv(phi, Yi)
                  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Yi)
                  ==
                    RRi[i]
                    #ifdef _withSpray
                  +  parcels.SYi(i, Yi)
                    #endif
                );

                if(outputZoneIndex > -1)
                {

                    //Pout << "Setting constraints" << endl;

                    labelList cells = mesh.cellZones()[outputZoneIndex];
                    scalarField tabY(cells.size());

                    forAll(tabY, czi)
                    {
                        tabY[czi] = YtmpTab[i][cells[czi]];
                    }

                    YEqn.setValues(cells, tabY);

                    //Pout << "Constraints set" << endl;


                }

                solve(YEqn, "Yi");
                */
                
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

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Ytracers.size(); i++)
        {
            if (Y[i].name() != inertSpecie)
            {
                volScalarField& Yi = Ytracers[i];

                fvScalarMatrix YtiEqn
                (
                    fvm::ddt(rho, Yi)
                  + mvConvection->fvmDiv(phi, Yi)
                  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Yi)
                    //#ifdef _withSpray
                  //-  parcels.SYi(i, Yi)
                    //#endif
                   //,
                   //"Yi"
                );
                
                if(!flamelets->assumeMixingLine())
                {
                    #ifdef _withSpray
                    YtiEqn -= parcels.SYi(i, Yi);
                    #endif
                }
                YtiEqn.solve("Yi");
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


    forAll(Ytracers, i)
    {
        Info << Ytracers[i].name() << ", max = " << max(Ytracers[i]).value() << ", min = " << min(Ytracers[i]).value() << endl;
    }




/*

    volScalarField noC =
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
    );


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
*/

