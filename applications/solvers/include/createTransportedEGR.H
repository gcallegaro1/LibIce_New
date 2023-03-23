//  *   *   *   *   Create trasported EGR, if needed    *   *   *   *   //

Switch solveEGRTransport("off");    //- To be included in "constant/thermophysicalProperties" dicitonary, if needed

if(thermo.found("solveEGRTransport"))
{
    solveEGRTransport = Switch(thermo.lookup("solveEGRTransport"));
    
    if(solveEGRTransport)
    {
        Info << "--> The EGR field with name 'transpEGR' will be trasported to consider EGR stratification." << nl
        << "    REMINDER: check the 'transpEGR' initialization at the beginning of the simulation!" << endl;
    }
    else
    {
        Info << "--> The EGR field will NOT be trasported but simply extracted from tabulation." << endl;
    }
}
else
{
    Info << "--> The EGR field will NOT be trasported but simply extracted from tabulation." << endl;
}


autoPtr<volScalarField> transpEGR(NULL);

if(solveEGRTransport)
{
    transpEGR = 
    new volScalarField
    (
        IOobject
        (
            "transpEGR",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    Info << "READ " << transpEGR().name() << " field, max = " << max(transpEGR()).value() << ", min = " << min(transpEGR()).value() << endl;
}
else
{
    transpEGR = 
    new volScalarField
    (
        IOobject
        (
            "transpEGR",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
}
