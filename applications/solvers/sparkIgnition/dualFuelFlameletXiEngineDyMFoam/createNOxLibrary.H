
    autoPtr<NOxLibrary> NOxLib
    (
        NOxLibrary::New
        (
            tableGenDict,
            runTime,
            flamelets.flameletsFuel1()  //CHECK!!<------
        )
    );

    volScalarField NOx
    (
        IOobject
        (
            "NOx",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    //fields.add(NOx);


    volScalarField NOxMix
    (
        IOobject
        (
            "NOxMix",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    //fields.add(NOxMix);

    volScalarField maxNOx
    (
        IOobject
        (
            "maxNOx",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    scalar globalThermNOxRR = 0;
    scalar globalThermNOxLib = 0;
    scalar globalThermNOxDestr = 0;


