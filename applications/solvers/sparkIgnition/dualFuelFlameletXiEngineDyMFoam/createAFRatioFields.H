// * * * Create Air-Fuel ratio fields * * * //

volScalarField actualAFRatio
(
    IOobject
    (
        "actualAFRatio",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField stoichAFRatio
(
    IOobject
    (
        "stoichAFRatio",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

//- Artificially impose actualEGR, for user-tests
Switch imposedActualEGR(false);
scalar imposedEGRVal = 0.0;

if(combustionProperties.found("imposedActualEGR"))
{
    imposedActualEGR = Switch(combustionProperties.lookup("imposedActualEGR"));
    
    if(imposedActualEGR)
    {
        imposedEGRVal = readScalar(combustionProperties.lookup("imposedEGRVal"));    
        Info << "--> WARNING! <--- USER-IMPOSED actualEGR = " << imposedEGRVal << endl;
    }
}
