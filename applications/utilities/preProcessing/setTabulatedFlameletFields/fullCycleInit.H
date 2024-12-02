Info << "--> Initialize EGR from mixture stratification" << endl;
Info << "Starting Z: max = " << max(Z).value() << ", min = " << min(Z).value() << endl;

// Compute EGR (NOTE: Z is the mass fraction of fuel!)
EGR = ::min(::max(dimensionedScalar("one", dimless, 1.0)  - composition.Y("O2")*(1.0 + .767/.233) - Z, 0.0), 1.0);
Info << "Initialized EGR: max = " << max(EGR).value() << " , min = " << min(EGR).value() << endl;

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

scalar stoichAFRatio;
// Can be imporved changing all flameletCombustionLibrary consistently
if (isA<premixedChemicalEquilibriumflameletLibrary>(*flamelets))
{
    const premixedChemicalEquilibriumflameletLibrary& flam = dynamic_cast<premixedChemicalEquilibriumflameletLibrary&>(*flamelets);
    stoichAFRatio = flam.alphaSt();
}
else
{
    // NOTE: keeping for compatibility, but this is correct only without EGR. 
    // Here I assume that the stoichiometricMixtureFraction of the tabulation is computed at 0% EGR
    stoichAFRatio = 1.0 / (flamelets->stoichiometricMixtureFraction()) - 1.0;
}

Info << "Stoichiometric AF ratio = " << stoichAFRatio << endl;

volScalarField actualAFRatio
(
    "actualAFRatio",
    ::max((dimensionedScalar("one", dimless, 1.0) - EGR)/::max(Z, SMALL) - dimensionedScalar("one", dimless, 1.0), SMALL)
);
Eqvr = dimensionedScalar("alphaSt", dimless, stoichAFRatio)/actualAFRatio;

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

Info << "Resulting Lambda: max = " << max(Lambda).value() << ", min = " << min(Lambda).value() << endl;
Info << "Resulting Eqvr: max = " << max(Eqvr).value() << ", min = " << min(Eqvr).value() << endl;

// Limit phi and lambda
EGR.correctBoundaryConditions();
Lambda.correctBoundaryConditions();
Lambda.correctBoundaryConditions();

EGR.write();
Eqvr.write();
Lambda.write();