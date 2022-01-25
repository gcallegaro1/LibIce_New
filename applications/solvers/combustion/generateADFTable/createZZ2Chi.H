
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
    


    label nFlamelets = 1;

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
        if (Zheader.typeHeaderOk<IOobject>(true))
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

        IOobject Iheader
        (
            "I_nf" + Foam::name(i),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        // check if field exists and can be read
        if (Iheader.typeHeaderOk<IOobject>(true))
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

           // Ifdefault.internalField() = 1.0;
            forAll(Ifdefault, celli)
            {
                Ifdefault[celli] = 1.0;
            }
            Ifdefault.correctBoundaryConditions();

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

PtrList<PtrList<volScalarField> > alphaPDF(zInterval.size());
PtrList<PtrList<volScalarField> > betaPDF(zInterval.size());

forAll(alphaPDF, zi)
{
    alphaPDF.set
    (
        zi, new PtrList<volScalarField>(z2Interval.size())
    );
    forAll(alphaPDF[zi], z2i)
    {
        alphaPDF[zi].set
        (
            z2i,
            new volScalarField
            (
                IOobject
                (
                    "alphaPDF_z"+Foam::name(zi)+"z2_"+Foam::name(z2i),
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero",dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }
}

forAll(betaPDF, zi)
{
    betaPDF.set
    (
        zi, new PtrList<volScalarField>(z2Interval.size())
    );
    forAll(betaPDF[zi], z2i)
    {
        betaPDF[zi].set
        (
            z2i,
            new volScalarField
            (
                IOobject
                (
                    "betaPDF_z"+Foam::name(zi)+"z2_"+Foam::name(z2i),
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero",dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }
}

forAll(zInterval, zi)
{
    Z = zInterval[zi];
    Z.correctBoundaryConditions();

    scalar maxZ2 = zInterval[zi]*(1.0 - zInterval[zi]);

    forAll(z2Interval, z2i)
    {

        Z2 = z2Interval[z2i]*maxZ2;
        Z2.correctBoundaryConditions();

        updateAlphaAndBeta(alphaPDF[zi][z2i], betaPDF[zi][z2i], Z, Z2);
    }
}

/*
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
*/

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
        dimensionedScalar("zero",dimless/dimTime, 0.0)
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
        dimensionedScalar("zero",dimless/dimTime, 0.0)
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
                    alphaPDF[0][0],
                    betaPDF[0][0],
                    ChiSt,
                    U,
                    stoichiometricMixtureFraction,
                    runTime,
                    combustionProperties
                )
            )
        );
    }

