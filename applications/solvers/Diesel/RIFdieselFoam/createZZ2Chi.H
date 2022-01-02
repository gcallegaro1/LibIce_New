
    label curFlameletIndex = 0;

    Switch implicitZ = true;
    Switch includeEvaporationOnUnburnedTemperature = true;
    Switch updateAlphaBetaInLoop = false;

    scalar ChiMax = -GREAT;

    if(combustionProperties.found("includeEvaporationOnUnburnedTemperature"))
    {
        includeEvaporationOnUnburnedTemperature = Switch(combustionProperties.lookup("includeEvaporationOnUnburnedTemperature"));
    }

    if(combustionProperties.found("updateAlphaBetaInLoop"))
    {
        updateAlphaBetaInLoop = Switch(combustionProperties.lookup("updateAlphaBetaInLoop"));
    }

    if(combustionProperties.found("implicitZ"))
    {
        implicitZ = Switch(combustionProperties.lookup("implicitZ"));
    }

    Switch sprayCellsOnChiSt = false;

    if(combustionProperties.found("sprayCellsOnChiSt"))
    {
        sprayCellsOnChiSt = Switch(combustionProperties.lookup("sprayCellsOnChiSt"));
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

        if(flameletProperties.readIfPresent("curFlameletIndex", curFlameletIndex))
        {
            curFlameletIndex = readLabel(flameletProperties.lookup("curFlameletIndex"));
        }

    }

    IOdictionary chemistryProperties
    (
        IOobject
        (
            "chemistryProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    label nFlamelets
    (
        readLabel
        (
            chemistryProperties.lookup
            (
                "nFlamelets"
            )
        )
    );

    labelList nFlameletsPerInjector
    (
        chemistryProperties.lookup
        (
            "nFlameletsPerInjector"
        )
    );

    if(sum(nFlameletsPerInjector) != nFlamelets)
    {
        FatalErrorIn("The sum of number of flamelets per injector does not match the total number of flamelets") << abort(FatalError);
    }

    if(nFlameletsPerInjector.size() != parcels.injectors().size())
    {
        FatalErrorIn("The size of nFlameletsPerInjector does not match the total number of available injectors") << abort(FatalError);
    }

    scalar cFuel
    (
        readScalar
        (
            chemistryProperties.lookup
            (
                "cFuel"
            )
        )
    );

    scalar hFuel
    (
        readScalar
        (
            chemistryProperties.lookup
            (
                "hFuel"
            )
        )
    );

    scalar oFuel = 0.0;

    if(chemistryProperties.found("oFuel"))
    {
        oFuel =
        readScalar
        (
            chemistryProperties.lookup
            (
                "oFuel"
            )
        );
    }

    scalar nFuel = 0.0;

    if(chemistryProperties.found("nFuel"))
    {
        nFuel =
        readScalar
        (
            chemistryProperties.lookup
            (
                "nFuel"
            )
        );
    }


    word fuelName
    (
        chemistryProperties.lookup
        (
            "fuelName"
        )
    );


// compute the stoichiometric mass air fuel ratio

    scalar stoichiometricMassAirFuelRatio =
        (cFuel + hFuel/4.0) * 32.0 * (1.0 + .766/.233) // O2 + N2 in air
        /
        (cFuel*12.0 + hFuel + oFuel*16.0 + nFuel*14.0);

    if(oFuel == 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel == 0 && nFuel != 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel != 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }


    PtrList<volScalarField> Fi(nFlamelets);
    PtrList<volScalarField> If(nFlamelets);

    scalarField ChiStMean(nFlamelets, 0);

    for(label i = 0; i < nFlamelets; i++)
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
                    "Z",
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

    volScalarField Z
    (
        IOobject
        (
            "Z",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    fields.add(Z);

    volScalarField Z2
    (
        IOobject
        (
            "Z2",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    fields.add(Z2);

    volScalarField Zsat
    (
        IOobject
        (
            "Zsat",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    volScalarField ChiFromGradZ
    (
        IOobject
        (
            "ChiFromGradZ",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",
        Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
    );

    volScalarField Chi
    (
        IOobject
        (
            "Chi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",
        Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
    );

    volScalarField ChiSt
    (
        IOobject
        (
            "ChiSt",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",
        Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
    );

    volScalarField ABY
    (
        IOobject
        (
            "ABY",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField CsiEvap
    (
        IOobject
        (
            "CsiEvap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField alphaPDF
    (
        IOobject
        (
            "alphaPDF",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField betaPDF
    (
        IOobject
        (
            "betaPDF",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    PtrList<autoPtr<scalarDissipationRate> > sdr(nFlamelets);

    forAll(sdr, i)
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
                    Z,
                    Z2,
                    Chi,
                    alphaPDF,
                    betaPDF,
                    ChiSt,
                    U,
                    stoichiometricMixtureFraction,
                    runTime,
                    combustionProperties
                )
            )
        );
    }


    Switch freezeChiAtEOI(false);

    if(combustionProperties.found("freezeChiAtEOI"))
    {
        freezeChiAtEOI = combustionProperties.found("freezeChiAtEOI");
    }

    scalarField eoiTimes(parcels.injectors().size());
    forAll(eoiTimes, kk)
    {
        eoiTimes[kk] = parcels.injectors()[kk].timeEnd();
    }

    scalar lastEOI = max(eoiTimes);

    scalarField lastChiStBeforeEOI(nFlamelets, 0.0);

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

/*
        if(flameletProperties.readIfPresent("lastChiStBeforeEOI", lastChiStBeforeEOI))
        {
            lastChiStBeforeEOI = (flameletProperties.lookup("lastChiStBeforeEOI"));
        }
*/

    }



    wordList rhozBoundaryTypes(Z.boundaryField().size());

    const volScalarField::Boundary& zbf = Z.boundaryField();

    rhozBoundaryTypes = zbf.types();

    volScalarField rhoZ
    (
        IOobject
        (
            "rhoZ",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity, 0.0),
        rhozBoundaryTypes
    );

    rhoZ = rho*Z;
    rhoZ.correctBoundaryConditions();

    //fields.add(rhoZ);

    // check if the spray is two-d and define properties for multiple flamelets

    // Check if the case is 2D wedge

    bool twoDSpray = false;
    vector axisOfSymmetry(vector::zero);
    vector axisOfWedge(vector::zero);
    vector axisOfWedgeNormal(vector::zero);
    scalar angleOfWedge = 0;

    const polyBoundaryMesh& bMesh = mesh.boundaryMesh();
    bool symPlaneExist = false;
    bool wedgeExist = false;
    label patches[2];
    label n=0;

    // check for the type of boundary condition
    forAll(bMesh, patchi)
    {
        if (isA<symmetryPolyPatch>(bMesh[patchi]))
        {
            symPlaneExist = true;
        }
        else if (isA<wedgePolyPatch>(bMesh[patchi]))
        {
            wedgeExist = true;
            patches[n++] = patchi;
        }
    }

    // if wedge exist we assume that this is a 2D run.
    twoDSpray = wedgeExist;

    if (twoDSpray)
    {
        if (n<2)
        {
            FatalErrorIn
            ("spray::(...) only one wedgePolyPatch found. ")
            <<
                "Please check you BC-setup."
            << abort(FatalError);
        }

        Info<< "Constructing two dimensional spray injection.";

        vector v1 = bMesh[patches[0]].faceAreas()[0];
        vector v2 = bMesh[patches[1]].faceAreas()[0];
        v1 /= mag(v1);
        v2 /= mag(v2);
        axisOfSymmetry = v1 ^ v2;
        axisOfSymmetry /= mag(axisOfSymmetry);

        // assuming that 'v2' is the 'front' face
        axisOfWedge = axisOfSymmetry ^ v2;
        axisOfWedge /= mag(axisOfWedge);

        axisOfWedgeNormal = axisOfSymmetry ^ axisOfWedge;
        axisOfWedgeNormal /= mag(axisOfWedgeNormal);

        scalar arcCos = (v1 & v2)/mag(v1);
        angleOfWedge = constant::mathematical::pi - ::acos(arcCos);

        Info<< "Calculated angle of wedge is "
            << angleOfWedge*180/constant::mathematical::pi << " deg."
            << endl;
    }
    else
    {
        if (symPlaneExist)
        {
            angleOfWedge = constant::mathematical::pi;
        }
    }



