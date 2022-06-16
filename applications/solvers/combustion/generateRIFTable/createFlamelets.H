
/*
if(!chemistryProperties.found("flameletCombustionLibraryType"))
{
    chemistryProperties.remove("flameletCombustionLibraryType");
    chemistryProperties.add("flameletCombustionLibraryType", "emptyLibrary");
    chemistryProperties.regIOobject::write();
}
*/

 Info << "test" << endl;

/*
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
 Info << "test1" << endl;
autoPtr<flameletCombustionLibrary> fLibrary
(
    flameletCombustionLibrary::New
    (
        tableGenDict,
        runTime
    )
);
*/

/*if(chemistry.found("fuelComposition"))
{
    dictionary fuelComposition(chemistry.subDict("fuelComposition"));
    wordList fuelNames(fuelComposition.lookup("fuelNames"));

    fLibrary->setIndexes(Y, fuelNames);
    Info << "setIndexes for flameletCombustionLibrary" << endl;
}*/

typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

PtrList<autoPtr<flameletCombustionModelType> > flamelets(nFlamelets);

scalar pAv = p.weightedAverage(mesh.V()).value();

scalar dpdtAv = 0.0;

Info << "creating flamelets" << endl;

forAll(flamelets, i)
{
    flamelets.set
    (
        i,
        new autoPtr<flameletCombustionModelType>
        (
            flameletCombustionModelType::New
            (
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

/*
autoPtr<flameletInteractionModel> interaction
(
    flameletInteractionModel::New(chemistryProperties, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction)
);
*/

scalarField ChiStOutput(nFlamelets, 0); 
boolList activeFlamelets(nFlamelets, false);


boolList mergedFlamelets(nFlamelets, false);
