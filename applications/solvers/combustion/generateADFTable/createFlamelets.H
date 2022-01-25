
/*
if(!chemistryProperties.found("flameletCombustionLibraryType"))
{
    chemistryProperties.remove("flameletCombustionLibraryType");
    chemistryProperties.add("flameletCombustionLibraryType", "emptyLibrary");
    chemistryProperties.regIOobject::write();
}
*/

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

if(chemistryProperties.found("fuelComposition"))
{
    dictionary fuelComposition(chemistryProperties.subDict("fuelComposition"));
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

scalarField ChiStOutput(nFlamelets, 0); 
boolList activeFlamelets(nFlamelets, false);


boolList mergedFlamelets(nFlamelets, false);
