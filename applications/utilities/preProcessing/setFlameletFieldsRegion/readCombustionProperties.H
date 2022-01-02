
IOdictionary combustionProperties
(
    IOobject
    (
        "combustionProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

dimensionedScalar Cchi
(
   combustionProperties.lookup("Cchi")
);

dimensionedScalar Sct
(
   combustionProperties.lookup("Sct")
);

dimensionedScalar rSct = 1.0 / Sct;

dimensionedScalar SchZ2
(
   combustionProperties.lookup("SchZ2")
);

dimensionedScalar rScZ2 = 1.0 / SchZ2;

scalar stoichiometricMixtureFraction
(
   readScalar(combustionProperties.lookup("stoichiometricMixtureFraction"))
);

Switch includeFuelEvaporation = false;

if(combustionProperties.found("includeFuelEvaporation"))
{
    includeFuelEvaporation = Switch(combustionProperties.lookup("includeFuelEvaporation"));
}