// * * *   Create the regress variable b field and read it if imposed by the user * * * //

autoPtr<volScalarField> bImposedField(NULL);
    
if(bImposed)
{
    Info << "--> Reading imposed regress variable b field" << endl;
    
    IOobject bImposedHeader
    (
        "b",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (bImposedHeader.typeHeaderOk<volScalarField>(true))
    {    
        bImposedField = 
        new volScalarField
        (
            IOobject
            (
                "b",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        Info << "READ " << bImposedField().name() << " field, max = " << max(bImposedField()).value() << ", min = " << min(bImposedField()).value() << endl;
    }
    else
    {
        FatalErrorIn(args.executable())
                << "No 'b' field is available! Please initialize it properly or remove the 'bImposed' flag." << nl << nl
                << exit(FatalError);
    }
}
else
{
    bImposedField = 
    new volScalarField
    (
        IOobject
        (
            "b",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    );
}
