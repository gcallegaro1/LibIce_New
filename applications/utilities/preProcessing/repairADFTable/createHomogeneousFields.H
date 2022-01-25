    wordList speciesNames(7);
    speciesNames[0] = "fuel";
    speciesNames[1] = "CO2";
    speciesNames[2] = "H2O";
    speciesNames[3] = "O2";
    speciesNames[4] = "N2";
    speciesNames[5] = "CO";
    speciesNames[6] = "H2";
    wordList fuelNames(1, "fuel");
    volScalarField homP
    (
        IOobject
        (
            "homP",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("press", dimPressure, pValues[0]),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField homT
    (
        IOobject
        (
            "homT",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("temp", dimTemperature, tValues[0]),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField homSh
    (
        IOobject
        (
            "homSh",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("hrr", dimEnergy/dimMass/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField homRho
    (
        IOobject
        (
            "homRho",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("dens", dimDensity, 1.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField homChi
    (
        IOobject
        (
            "homChi",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("temp", dimless/dimTime, ChiInterval[0]),
        zeroGradientFvPatchScalarField::typeName
    );

   volScalarField homZ
   (
       IOobject
       (
           "homZ",
           runTime.timeName(),
           mesh
       ),
       mesh,
       dimensionedScalar("temp", dimless, zValues[0]),
       zeroGradientFvPatchScalarField::typeName
   );

    volScalarField homZ2
    (
        IOobject
        (
            "homZ2",
            runTime.timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("temp", dimless, z2Values[0]),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField homC
    (
       IOobject
       (
           "homZ2",
           runTime.timeName(),
           mesh
       ),
       mesh,
       dimensionedScalar("temp", dimless, cValues[0]),
       zeroGradientFvPatchScalarField::typeName
    );

    PtrList<volScalarField> homY(7);
    PtrList<volScalarField> homOutputY(nurseFLibrary->outputSpecies().size());
    forAll(homY, i)
    {
        homY.set
        (
            i,
            new volScalarField
            (
               IOobject
               (
                   speciesNames[i],
                   runTime.timeName(),
                   mesh
               ),
               mesh,
               dimensionedScalar("temp", dimless, 0),
               zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    nurseFLibrary->setIndexes(homY, fuelNames);

    forAll(homOutputY, i)
    {
        homOutputY.set
        (
            i,
            new volScalarField
            (
               IOobject
               (
                   "homOutputY"+Foam::name(i),
                   runTime.timeName(),
                   mesh
               ),
               mesh,
               dimensionedScalar("temp", dimless, 0),
               zeroGradientFvPatchScalarField::typeName
            )
        );
    }
