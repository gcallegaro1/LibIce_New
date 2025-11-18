 volScalarField gamma
    (
        IOobject
        (
             "gamma",
            runTime.timeName(),
            mesh
        ),
        thermo.gamma()
    );

    gamma.writeOpt() = IOobject::AUTO_WRITE;

    if (runTime.write())
    {
        gamma.write();
    }
