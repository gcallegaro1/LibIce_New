Info << "--> Initialize EGR from mixture stratification" << endl;
          
Info << "Starting Z: max = " << max(Z).value() << ", min = " << min(Z).value() << endl;



//- Eqvr and Lambda calculation for output

volScalarField Eqvr
(
    IOobject
    (
        "Eqvr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

scalar stoichAFRatio = 1.0 / (flamelets->stoichiometricMixtureFraction()) - 1.0;

forAll(Eqvr, celli)
{
    scalar actualAFRatio = 1.0 / (Z[celli] + SMALL) - 1.0;
    Eqvr[celli] = stoichAFRatio/(actualAFRatio+SMALL); 
}

Eqvr.correctBoundaryConditions();

volScalarField Lambda
(
    IOobject
    (
        "Lambda",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    1.0/Eqvr
);

Lambda.correctBoundaryConditions();

Info << "Resulting Lambda: max = " << max(Lambda).value() << ", min = " << min(Lambda).value() << endl;
Info << "Resulting Eqvr: max = " << max(Eqvr).value() << ", min = " << min(Eqvr).value() << endl;



//- EGR calculation

word fuelName = fuelNames[0];

forAll(EGR, celli)
{
    EGR[celli] = (1.0 - (composition.Y(fuelName)[celli] + composition.Y("O2")[celli]*(1.0 + .766/.233)));
}

EGR.max(0.0);
EGR.min(1.0);
        
EGR.correctBoundaryConditions();
EGR.write();

Info << "Initialized EGR: max = " << max(EGR).value() << " , min = " << min(EGR).value() << endl;

                                
                                
                                
                                

