IOdictionary sprayProperties
(
    IOobject
    (
        "sprayCloudProperties",
        runTimeSource.constant(),
        meshSource,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

IOdictionary thermophysicalProperties
(
    IOobject
    (
        "thermophysicalProperties",
        runTimeSource.constant(),
        meshSource,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

dictionary projectMassDensityData(sprayProperties.subDict("projectMassDensity"));


scalar tStart(readScalar(projectMassDensityData.lookup("tStart")));

scalar tStartCumulative(readScalar(projectMassDensityData.lookup("tStartCumulative")));
scalar tEndCumulative(readScalar(projectMassDensityData.lookup("tEndCumulative")));
scalar nCumulativeIters = 1.0;

scalar portionOfWedge = 1.0;

if(projectMassDensityData.found("portionOfWedge"))
{
    portionOfWedge =  readScalar(projectMassDensityData.lookup("portionOfWedge"));
}

scalar invPortionOfWedge = 1.0 / portionOfWedge;

scalar minX(readScalar(projectMassDensityData.lookup("minX")));
scalar maxX(readScalar(projectMassDensityData.lookup("maxX")));

scalar minY(readScalar(projectMassDensityData.lookup("minY")));
scalar maxY(readScalar(projectMassDensityData.lookup("maxY")));

scalar deltaY(readScalar(projectMassDensityData.lookup("deltaY")));

labelList cellsToProbe(0);

forAll(meshTarget.C(), celli)
{
    if(meshTarget.C()[celli].x() >= minX && meshTarget.C()[celli].x() <= maxX)
    {
        cellsToProbe.append(celli);
    }
}

volScalarField probedCells
(
    IOobject
    (
        "probedCells",
        runTimeTarget.timeName(),
        meshTarget,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    meshTarget,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

forAll(cellsToProbe, celli)
{
   probedCells[cellsToProbe[celli]] = 1.0;
}

probedCells.write();


volScalarField cumulativeTauOD
(
    IOobject
    (
        "cumulativeTauOD",
        runTimeTarget.timeName(),
        meshTarget,
        IOobject::NO_READ,
        IOobject::NO_WRITE
     ),
     meshTarget,
     dimensionedScalar("zero", dimless, 0.0),
     zeroGradientFvPatchScalarField::typeName
);

dictionary interpolationSchemes(sprayProperties.subDict("solution").subDict("interpolationSchemes"));

label nPoints(readScalar(projectMassDensityData.lookup("nPoints")));
vector axis(projectMassDensityData.lookup("penetrationAxis"));
scalarField thresholds(projectMassDensityData.lookup("thresholds"));
vector injectorPosition(projectMassDensityData.lookup("injectorPosition"));

fileName path = args.rootPath()+"/"+args.globalCaseName();

List<OFstream*> voidFractionPenetrations(thresholds.size());

forAll(voidFractionPenetrations, i)
{
    voidFractionPenetrations[i] = new OFstream(path+"/spIOTn"+Foam::name(nPoints)+"t"+Foam::name(thresholds[i])+".dout");
}
