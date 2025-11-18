word mixtureFractionVarianceEvaporationModel = "none";

if(includeSprayOnVariance)
{
    mixtureFractionVarianceEvaporationModel = word(combustionProperties.lookup("mixtureFractionVarianceEvaporationModel"));
}

//scalar stoichiometricMixtureFraction(readScalar(combustionProperties.lookup("stoichiometricMixtureFraction"))) ;
scalar minFuelVap(readScalar(combustionProperties.lookup("minFuelVap"))) ;

//Switch includeEvaporationOnUnburnedTemperature(combustionProperties.lookup("includeEvaporationOnUnburnedTemperature"));

volScalarField I
(
    IOobject
    (
        "I",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("one", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField alphaPDF
(
    IOobject
    (
        "alphaPDF",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


volScalarField betaPDF
(
    IOobject
    (
        "betaPDF",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField ChiSt
(
    IOobject
    (
        "ChiSt",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",
    Cchi.dimensions()*turbulence->epsilon()().dimensions()/turbulence->k()().dimensions()*Z2.dimensions(), 0.0)
);

scalar stoichiometricMixtureFraction1 = flamelets->stoichiometricMixtureFraction1();

scalar stoichiometricMixtureFraction2 = flamelets->stoichiometricMixtureFraction2();

volScalarField stoichiometricMixtureFractionAvVol = stoichiometricMixtureFraction1*ZFuel1/(ZFuel1+ZFuel2+SMALL)+stoichiometricMixtureFraction2*ZFuel2/(ZFuel1+ZFuel2+SMALL);

scalar stoichiometricMixtureFractionAv = average(stoichiometricMixtureFractionAvVol.internalField()).value();

Pout<<"Stoichiometric Mixture Fraction 1: "<<stoichiometricMixtureFraction1<<endl;
Pout<<"Stoichiometric Mixture Fraction 2: "<<stoichiometricMixtureFraction2<<endl;
Pout<<"Average Stoichiometric Mixture Fraction: "<<stoichiometricMixtureFractionAv<<endl;

autoPtr<scalarDissipationRate> sdr
(
    scalarDissipationRate::New
    (
        I,
        rho,
        ZFuel1+ZFuel2,
        Z2Fuel1+Z2Fuel2,
        Chi,
        alphaPDF,
        betaPDF,
        ChiSt,
        U,
        //stoichiometricMixtureFraction1*ZFuel1/(ZFuel1+ZFuel2)+stoichiometricMixtureFraction2*ZFuel2/(ZFuel1+ZFuel2),
        stoichiometricMixtureFractionAv,
        runTime,
        combustionProperties
    )
);


volScalarField ABY
(
    IOobject
    (
        "ABY",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField CsiEvap
(
    IOobject
    (
        "CsiEvap",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

scalarField fuelVolFractions(0);
scalar fuelHl = 0;


/*if(flamelets->includeFuelEvaporation() && flamelets->assumeMixingLine())
{

    fuelVolFractions.setSize(parcels.composition().liquids().size());

    forAll(fuelVolFractions, fi)
    {
        fuelVolFractions[fi] = parcels.composition().liquids().properties()[fi].X();
    }

    scalar totFuelVol = sum(fuelVolFractions);

    fuelVolFractions /= totFuelVol;

    Info << "Fuel volume fractions are:" << endl;
    forAll(fuelVolFractions, fi)
    {
        Info << "fuel : " << Y[dieselSpray.liquidToGasIndex()[fi]].name() << ", vol fraction = " << fuelVolFractions[fi]*100.0 << "%" << endl;
    }

    fuelHl = dieselSpray.fuels().hl(1e5, tFuelMixingLine, fuelVolFractions);

    Info << "Fuel latent heat of evaporation is: " << fuelHl << " J/kg" << endl;

}*/



