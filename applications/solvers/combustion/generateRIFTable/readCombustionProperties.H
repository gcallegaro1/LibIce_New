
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

scalar minFuelVap
(
   readScalar(combustionProperties.lookup("minFuelVap"))
);

scalar minFuelForClonedFlamelets
(
    minFuelVap
);

if(combustionProperties.found("minFuelVapForClonedFlamelets"))
{
    minFuelForClonedFlamelets = readScalar(combustionProperties.lookup("minFuelVapForClonedFlamelets"));
}


scalar minEvaporatedMass = 0;

if(combustionProperties.found("minEvaporatedMass"))
{
    minEvaporatedMass = readScalar(combustionProperties.lookup("minEvaporatedMass"));
}

Switch includeSprayOnVariance(false);

if(combustionProperties.found("includeSprayOnVariance"))
{
    includeSprayOnVariance = Switch(combustionProperties.lookup("includeSprayOnVariance"));
}

scalar chiVarDiff
(
    readScalar(combustionProperties.lookup("chiVarDiff"))
);

word mixtureFractionVarianceEvaporationModel = "none";

if(includeSprayOnVariance)
{
    mixtureFractionVarianceEvaporationModel = word(combustionProperties.lookup("mixtureFractionVarianceEvaporationModel"));
}

scalar minChiForFlamelet(combustionProperties.lookupOrDefault("minChiForFlamelet", 0.0));

if(minChiForFlamelet > SMALL )
{
    Info << "minChiForFlamelet = " << minChiForFlamelet << endl;
}

