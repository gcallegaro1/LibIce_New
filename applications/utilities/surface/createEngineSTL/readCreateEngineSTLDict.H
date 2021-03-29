// Construct control dictionary
IOdictionary createEngineSTLDict
(
    dictIO
);


convertToMeters =
    createEngineSTLDict.lookupOrDefault<scalar>("convertToMeters",1.0);

// unused. What is it intended for?
// const Switch mergeSTLsurfaces =
// createEngineSTLDict.lookupOrDefault<Switch>("mergeSTLsurfaces",false);

const word intakeLiftFile =
    createEngineSTLDict.subDict("intakeValves").lookup("intakeLiftFile");
const word exhaustLiftFile =
    createEngineSTLDict.subDict("exhaustValves").lookup("exhaustLiftFile");

const scalar intakeMinLift =
    readScalar
    (
        createEngineSTLDict.subDict("intakeValves").lookup("intakeMinLift")
    );

const scalar exhaustMinLift =
    readScalar
    (
        createEngineSTLDict.subDict("exhaustValves").lookup("exhaustMinLift")
    );

const Switch moveSTLpoints =
    createEngineSTLDict.lookupOrDefault<Switch>("moveSTLpoints",false);

const word readCrankAnglesFrom  =
    createEngineSTLDict.lookup("readCrankAnglesFrom");
    
const Switch valveNormalFromUser =
    createEngineSTLDict.lookupOrDefault<Switch>("valveNormalFromUser",false);

const fileName outFileName
(
    word(createEngineSTLDict.lookup("stlFileName"))+".stl"
);

const fileName inFileName
(
    word(createEngineSTLDict.lookup("CAfileName"))
);
PtrList< const word> patchNameForNormal(3);

// list of patches to move: 0=intake valve; 1=exhaustValve; 2=piston
PtrList<wordList> patchesToMove(3);

// intake valve
patchNameForNormal.set
(
    0,
    new word
    (
        createEngineSTLDict.subDict("intakeValves").
            lookup("calculateSurfaceNormals")
    )
);

patchesToMove.set
(
    0,
    new wordList
    (
        createEngineSTLDict.subDict("intakeValves").lookup("patchesToMove")
    )
);

// ----------------

scalarList crankAngles(1);


//exhaust valves
patchNameForNormal.set
(
    1,
    new word
    (
        createEngineSTLDict.subDict("exhaustValves")
            .lookup("calculateSurfaceNormals")
    )
);

patchesToMove.set
(
    1,
    new wordList
    (
        createEngineSTLDict.subDict("exhaustValves").lookup("patchesToMove")
    )
);

//piston
patchNameForNormal.set
(
    2,
    new word
    (
        createEngineSTLDict.lookup("cylCrossSect")
    )
);

patchesToMove.set
(
    2,
    new wordList
    (
        createEngineSTLDict.subDict("piston").lookup("patchesToMove")
    )
);

// read crankAngles
if (readCrankAnglesFrom == "dict")
{
    createEngineSTLDict.lookup("crankAngles") >> crankAngles;
}
else if (readCrankAnglesFrom == "file")
{
    //      const fileName tempFileName(runTime.caseName()/"moveOutput.txt");
    const fileName tempFileName(inFileName);
    IFstream tempTime(tempFileName);
    scalar temp;
    tempTime.read(temp);
    Info << "temp = " << temp << endl;
    crankAngles= temp;
}

//fioccmar
const fileName intakeLiftFileName(runTime.constant()/intakeLiftFile);
IFstream intakeLifts(intakeLiftFileName);

const fileName exhaustLiftFileName(runTime.constant()/exhaustLiftFile);
IFstream exhaustLifts(exhaustLiftFileName);

if (!intakeLifts.good())
{
    FatalErrorIn("surfaceEngineCreate.C")
    << "cannot read from file: " << intakeLiftFileName << endl
        << exit(FatalError);
}

if (!exhaustLifts.good())
{
    FatalErrorIn("surfaceEngineCreate.C")
    << "cannot read from file: " << exhaustLiftFileName << endl
        << exit(FatalError);
}


const word orientPatchAsX =
    createEngineSTLDict.lookupOrDefault<word>("orientPatchAsX","none");

triSurface combinedSurf;
