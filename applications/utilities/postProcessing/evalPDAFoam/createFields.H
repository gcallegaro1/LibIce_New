Info << "Reading spray evaluation properties" << endl;

IOdictionary sprayEvalProperties
(
    IOobject
    (
        "sprayEvalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);


typedef VectorSpace<Vector<vector>, vector, 2> vectorPair;
typedef VectorSpace<Vector<scalar>, scalar, 2> pair;
typedef VectorSpace<Vector<scalar>, scalar, 3> triple;

List<triple> pdaPoints(sprayEvalProperties.lookup("pda"));
scalar probeRadius(readScalar(sprayEvalProperties.lookup("probeRadius")));

scalar tStart(readScalar(sprayEvalProperties.lookup("tStart")));

/*
IOPtrList<injector> injectors
(
       IOobject
        (
            "injectorProperties",
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        injector::iNew(runTime)
);


vector ip(injectors[0].properties()->position(0));
vector id(injectors[0].properties()->direction(0,0));

autoPtr<liquidMixtureProperties> fuel
(
        liquidMixtureProperties::New
        (
            mesh.lookupObject<dictionary>("thermophysicalProperties").subDict("liquids")
        )
);
*/
