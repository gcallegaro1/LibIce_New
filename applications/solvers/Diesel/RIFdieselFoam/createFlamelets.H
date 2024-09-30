

IOdictionary tableGenDict
(
    IOobject
    (
        "chemistryTableProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

autoPtr<flameletCombustionLibrary> fLibrary
(
    flameletCombustionLibrary::New
    (
        tableGenDict,
        runTime
    )
);


if(chemistry.found("fuelComposition"))
{
    dictionary fuelComposition(chemistry.subDict("fuelComposition"));
    wordList fuelNames(fuelComposition.lookup("fuelNames"));

    fLibrary->setIndexes(Y, fuelNames);
}

typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

PtrList<autoPtr<flameletCombustionModelType> > flamelets(nFlamelets);

scalar pAv = p.weightedAverage(mesh.V()).value();
volScalarField dpdt = fvc::ddt(p);
scalar dpdtAv = dpdt.weightedAverage(mesh.V()).value();

forAll(flamelets, i)
{

    flamelets.set
    (
        i,
        new autoPtr<flameletCombustionModelType>
        (
            flameletCombustionModelType::New
            (
//                "flameletRegion"+Foam::name(i),
                mesh,
                pAv,
                dpdtAv,
                i,
                sdr[i],
                fLibrary
            )
        )
    );
}

#ifndef _dualFuelRIF

autoPtr<flameletInteractionModel> interaction
(
    flameletInteractionModel::New(chemistry, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction)
);

scalarField ChiStOutput(nFlamelets, 0);
boolList activeFlamelets(nFlamelets, false);


boolList mergedFlamelets(nFlamelets, false);



PtrList<volScalarField> Ytemp(Y.size());
forAll(Ytemp, ns)
{
    Ytemp.set
    (
        ns,
        new volScalarField(Y[ns].name()+"temp",Y[ns])
    );
    volScalarField::Internal& ytif = Ytemp[ns];
    scalarField& ytifVals = ytif;
    ytifVals = 0.0;
    Ytemp[ns].correctBoundaryConditions();
}

scalarField flameletAge(nFlamelets, 0);

scalar minFlameletAge(1e-5);

if(chemistry.found("minFlameletAge"))
{
    minFlameletAge = readScalar(chemistry.lookup("minFlameletAge"));
}

Switch freezeSDR(false);


if(chemistry.found("freezeSDR"))
{
    minFlameletAge = Switch(chemistry.lookup("freezeSDR"));
}


#endif

