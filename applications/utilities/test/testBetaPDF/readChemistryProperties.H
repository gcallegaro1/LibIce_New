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
    
    scalar nInterpolationLevels(readScalar(chemistryProperties.lookup("nInterpolationLevels"))); 
    scalar NPdfInterp(readScalar(chemistryProperties.lookup("NPdfInterp"))); 
    scalar MPdfInterp(readScalar(chemistryProperties.lookup("MPdfInterp"))); 
    
//     scalar coneAngle(readScalar(control.lookup("angle")));
