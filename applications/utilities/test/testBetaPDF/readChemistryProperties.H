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

    scalarField zValues(chemistryProperties.lookup("zValues")); 
    scalarField segZ2Values(chemistryProperties.lookup("segZ2Values")); 
