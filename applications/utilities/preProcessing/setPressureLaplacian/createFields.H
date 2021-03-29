    Info<< "Reading field T\n" << endl;


    volScalarField T
    (
        IOobject
        (
            "T",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );


    volScalarField p
    (
        IOobject
        (
            "p",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    volScalarField TLaplacian
    (
        IOobject
        (
            "TLaplacian",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", T.dimensions(), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField pLaplacian
    (
        IOobject
        (
            "pLaplacian",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", p.dimensions(), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField::Internal& TLaplacianInt = TLaplacian;
    TLaplacianInt = T.internalField();

    volScalarField::Internal& pLaplacianInt = pLaplacian;
    pLaplacianInt = p.internalField();

    Info<< "Reading transportProperties\n" << endl;

    IOdictionary thermophysicalProperties
    (
        IOobject
        (
            "thermophysicalProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );


    Info<< "Reading diffusivity DT\n" << endl;

    dimensionedScalar DT
    (
        thermophysicalProperties.lookup("DT")
    );

    Info<< "Reading diffusivity DP\n" << endl;

    dimensionedScalar DP
    (
        thermophysicalProperties.lookup("DP")
    );


    volScalarField solvedCells
    (
        IOobject
        (
            "solvedCells",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName

    );
