// Construct control dictionary
IOdictionary createEngineSTLDict
(
    dictIO
);


convertToMeters =
    createEngineSTLDict.lookupOrDefault<scalar>("convertToMeters",1.0);

const word intakeLiftFile =
    createEngineSTLDict.subDict("intakeValves").lookup("intakeLiftFile");
const word exhaustLiftFile =
    createEngineSTLDict.subDict("exhaustValves").lookup("exhaustLiftFile");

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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Define and read intake/exhaust valves min lifts

DynamicList<scalar> componentsMinLifts(0);                  //- Min lifts. First 2 elements will be: 0=intake valve; 1=exhaustValve.
                                                            //  Then, all other additional generic moving components.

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
    
componentsMinLifts.append(intakeMinLift);
componentsMinLifts.append(exhaustMinLift);




//- Define and read intake/exhaust valves lift profiles

DynamicList< autoPtr<IFstream> > componentsLifts(0);        //- Lift profiles. First 2 elements will be: 0=intake valve; 1=exhaustValve.
                                                            //  Then, all other additional generic moving components.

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

componentsLifts.append
(
    autoPtr<IFstream>
    (   
        new IFstream
        (
            intakeLiftFileName
        )
    )
);

componentsLifts.append
(
    autoPtr<IFstream>
    (   
        new IFstream
        (
            exhaustLiftFileName
        )
    )
);

// * * * Read additional generic moving components * * * //

#include "readGenericMovingComponents.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Define lists
PtrList< const word > patchNameForNormal(0);    //- Name of the patches to calculate the moving axis of the i-th component, as normal direction.
PtrList< wordList > patchesToMove(0);           //- List of patches names of the i-th component, that need to be moved.
PtrList< const vector > userValveNormal(0);     //- List of moving axis manually defined by the user (if specified).
scalarList crankAngles(1);                      //- List of crank-angles, defining the user-defined times for movements.


//PtrList< const word> patchNameForNormal(3);
//PtrList<wordList> patchesToMove(3);

#include "createPatchesLists.H"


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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Define global STL surface

triSurface combinedSurf;



//- Other

const word orientPatchAsX =
    createEngineSTLDict.lookupOrDefault<word>("orientPatchAsX","none");


