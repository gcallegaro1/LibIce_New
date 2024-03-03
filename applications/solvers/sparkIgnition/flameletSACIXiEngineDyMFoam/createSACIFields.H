    // fields for knock

    volScalarField cFresh
    (
        IOobject
        (
            "cFresh",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );
    
    volScalarField cTot
    (
        IOobject
        (
            "cTot",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );
