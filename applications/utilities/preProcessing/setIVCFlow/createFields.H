Info << "Reading engine geometry" << endl;
IOdictionary engineGeometry
(
    IOobject
    (
        "engineGeometry",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

//Engine geometrical parameters:
dimensionedScalar stroke ( engineGeometry.lookup("stroke") );
dimensionedScalar bore ( engineGeometry.lookup("bore") );
dimensionedScalar rpm ( engineGeometry.lookup("rpm") );
scalar cylinderRadius = bore.value()/2.0;

Info << "stroke: " << stroke << endl;
Info << "bore: " << bore << endl;
Info << "rpm: " << rpm << endl ;
Info << endl;

// Source control dictionaries
Info << "Sourcing control dictionaries" << endl;
dictionary geometryDict = setEngineIVCflowDict.subDict("geometry");
dictionary turbulenceDict = setEngineIVCflowDict.subDict("turbulence");

dictionary swirlDict = setEngineIVCflowDict.subDict("swirl");
dictionary tumbleDict = setEngineIVCflowDict.subDict("tumble");
dictionary crossTumbleDict = setEngineIVCflowDict.subDict("crossTumble");

Info << "swirl: " << swirlDict.lookup<Switch>("active") << endl;
Info << "tumble: " << tumbleDict.lookup<Switch>("active") << endl;
Info << "cross tumble: " << crossTumbleDict.lookup<Switch>("active") << endl;
Info << endl;

// Fields
Info << "Creating fields" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);
U = dimensionedVector("zeroVel", U.dimensions(), vector::zero);

volVectorField U_swirl("U_swirl", U);
volVectorField U_tumble("U_tumble", U);
volVectorField U_crossTumble("U_crossTumble", U);
volVectorField U_piston("U_piston", U);