
    label curFlameletIndexFuel2 = nFlamelets;

    if(combustionProperties.found("updateAlphaBetaInLoop"))
    {
        updateAlphaBetaInLoop = Switch(combustionProperties.lookup("updateAlphaBetaInLoop"));
    }

    {
        IOdictionary flameletProperties
        (
            IOobject
            (
                "flameletData",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE,
                false
            )
        );

        if(flameletProperties.readIfPresent("curFlameletIndexFuel2", curFlameletIndexFuel2))
        {
            curFlameletIndexFuel2 = readLabel(flameletProperties.lookup("curFlameletIndexFuel2"));
        }

    }

    label nFlameletsFuel2
    (
        readLabel
        (
            chemistryProperties.lookup
            (
                "nFlameletsFuel2"
            )
        )
    );

    label nTotalFlamelets = nFlamelets + nFlameletsFuel2;


    word fuelNameFuel2
    (
        chemistryProperties.lookup
        (
            "fuelNameFuel2"
        )
    );


    //PtrList<volScalarField> Fi(nFlamelets);
    //PtrList<volScalarField> If(nFlamelets);
    Fi.setSize(nTotalFlamelets);
    If.setSize(nTotalFlamelets);
    ChiStMean.setSize(nTotalFlamelets);

    for(label i = nFlamelets; i < nTotalFlamelets; i++)
    {

        IOobject Zheader
        (
            "Fi_nf" + Foam::name(i),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        // check if field exists and can be read
        if(Zheader.typeHeaderOk<volScalarField>(true))
        {

            Info << "FOUND " << "Fi_nf" + Foam::name(i) << endl; 
            
            Fi.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "Fi_nf" + Foam::name(i),
                        runTime.timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );

        }
        else
        {
            volScalarField Zdefault
            (
                IOobject
                (
                    "ZFuel2",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            );

            Fi.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "Fi_nf" + Foam::name(i),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    Zdefault
                )
            );

        }


        fields.add(Fi[i]);


        IOobject Iheader
        (
            "I_nf" + Foam::name(i),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        // check if field exists and can be read
        if(Iheader.typeHeaderOk<volScalarField>(true))
        {
            

            
            If.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "I_nf" + Foam::name(i),
                        runTime.timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );

        }
        else
        {
            volScalarField Ifdefault
            (
                IOobject
                (
                    "I",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            );

            If.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "I_nf" + Foam::name(i),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    Ifdefault
                )
            );

        }

    }

    volScalarField ZFuel2
    (
        IOobject
        (
            "ZFuel2",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    fields.add(ZFuel2);

    volScalarField ZGlobal
    (
        IOobject
        (
            "ZGlobal",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        Z + ZFuel2
    );

    volScalarField ChiStFuel2
    (
        IOobject
        (
            "ChiStFuel2",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",
        Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
    );

    sdr.setSize(nTotalFlamelets);

    for(label i = nFlamelets; i < nTotalFlamelets; i++)
    {
        sdr.set
        (
            i,
            new autoPtr<scalarDissipationRate>
            (
                scalarDissipationRate::New
                (
                    If[i],
                    rho,
                    ZGlobal,
                    Z2,
                    Chi,
                    alphaPDF,
                    betaPDF,
                    ChiStFuel2,
                    U,
                    stoichiometricMixtureFractionFuel2,
                    runTime,
                    combustionProperties
                )
            )
        );
    }

    wordList nozzlePatchNames(combustionProperties.lookup("nozzlePatchNames"));
    
    labelList nozzlePatchIndexes(nozzlePatchNames.size());
    
    forAll(nozzlePatchIndexes, i)
    {
        label patchID = mesh.boundaryMesh().findPatchID(nozzlePatchNames[i]);
        if(patchID < 0)
        {
            FatalErrorIn("cannot find patch called ") << nozzlePatchNames[i] << abort(FatalError) << endl;
        }
        nozzlePatchIndexes[i] = patchID;
    }



