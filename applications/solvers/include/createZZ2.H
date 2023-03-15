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

    volScalarField Chi
    (
        IOobject
        (
            "Chi",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero",
        Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
    );
