Info<< "Reading engine geometry\n" << endl;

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

//Engine geometrical parameters (mandatory)
dimensionedScalar stroke
(
    engineGeometry.lookup("stroke")
);

dimensionedScalar rpm
(
    engineGeometry.lookup("rpm")
);

dimensionedScalar bore
(
    engineGeometry.lookup("bore")
);

//Swirl
dimensionedScalar swirlRPMRatio
(
    engineGeometry.lookupOrDefault<dimensionedScalar>
    (
        "swirlRPMRatio",
        dimensionedScalar(0.0)
    )
);

vector swirlAxis(0, 0, 1);
vector swirlCenter(0, 0, 0);
dimensionedScalar swirlProfile(0.0);
Switch isSwirl(false);

if (engineGeometry.found("swirlRPMRatio"))
{
    swirlAxis = engineGeometry.lookup<vector>("swirlAxis");
    swirlCenter = engineGeometry.lookup<vector>("swirlCenter");
    swirlProfile = engineGeometry.lookup<dimensionedScalar>("swirlProfile");
    
    isSwirl = true;
}

//Tumble
dimensionedScalar tumbleRPMRatio(0.0);
vector tumbleAxis(0, 1, 0);
scalar alphaTumble(0.7);
scalar betaTumble(3.11);

Switch tumbleCenterOnCylAxis(true);
Switch tumbleCenterAtChamberCenter(true);
Switch computeTumbleOnPlane(true);
Switch adaptTumbleFlow(true);
Switch useSimplifiedGeometryForTumble(true);
Switch originalDecomposeParDict(true);

scalar procForTumbleAdaptation(1);
Switch parallelRunForTumbAdapt(false);

Switch turbulenceFromStabilization(false);
Switch adaptedTumble(false);    //Needed for TKE initialization from tumble adaptation

Switch isTumble(false);

if (engineGeometry.found("tumbleDict"))
{
    Info << "Found tumbleDict" << endl;
    
    dictionary tumbleDict = engineGeometry.subDict("tumbleDict");
    
    tumbleRPMRatio = tumbleDict.lookup<dimensionedScalar>("tumbleRPMRatio");
    tumbleAxis = tumbleDict.lookup<vector>("tumbleAxis");
    
    Info
    << "    tumbleRPMRatio: " << tumbleRPMRatio << nl
    << "    tumbleAxis: " << tumbleAxis << endl;
    
    //Tumble shape parameters:
    if (tumbleDict.found("tumbleShapeParameters"))
    {
        dictionary tumbleShapeParameters(tumbleDict.subDict("tumbleShapeParameters"));

        alphaTumble = readScalar(tumbleShapeParameters.lookup("alpha"));
        betaTumble = readScalar(tumbleShapeParameters.lookup("beta"));
        
        if ((alphaTumble >= 1.0) || (alphaTumble <= 0.0))
        {
            FatalErrorIn("setEngineIVCflow/createFields.H")
            << "'alpha' parameter for tumble flow-field initialization must be in range (0.0, 1.0)."
            << endl
            << exit(FatalError);
        }
        
        
        if ((betaTumble <= 0.0))
        {
            FatalErrorIn("setEngineIVCflow/createFields.H")
            << "'beta' parameter for tumble flow-field initialization must be greater then 0."
            << endl
            << exit(FatalError);
        }
    }
    
    Info << "    Shape parameters for tumble flow-field initialization are:" << endl
    << "        alpha: " << alphaTumble << endl
    << "        beta: " << betaTumble << endl;
    
    //Other parameters:
    if (tumbleDict.found("CkuTumble"))
    {
        scalar CkuTumble = readScalar(tumbleDict.lookup("CkuTumble"));
        
        Info << "    CkuTumble: " << CkuTumble << endl;
        
        tumbleRPMRatio = tumbleRPMRatio*CkuTumble;
        Info << "    EFFECTIVE tumble ratio: " << tumbleRPMRatio.value() << endl;
    }
    
    if (tumbleDict.found("tumbleCenterOnCylAxis"))
    {
        tumbleCenterOnCylAxis = tumbleDict.lookup<Switch>("tumbleCenterOnCylAxis");
        Info << "    tumbleCenterOnCylAxis: " << tumbleCenterOnCylAxis << endl;
    }
    
    if (tumbleDict.found("tumbleCenterAtChamberCenter"))
    {
        tumbleCenterAtChamberCenter = tumbleDict.lookup<Switch>("tumbleCenterAtChamberCenter");
        Info << "    tumbleCenterAtChamberCenter: " << tumbleCenterAtChamberCenter << endl;
    }
    
    if (tumbleDict.found("computeTumbleOnPlane"))
    {
        computeTumbleOnPlane = tumbleDict.lookup<Switch>("computeTumbleOnPlane");
        Info << "    computeTumbleOnPlane: " << computeTumbleOnPlane << endl;
    }
    
    if (tumbleDict.found("adaptTumbleFlow"))
    {
        adaptTumbleFlow = tumbleDict.lookup<Switch>("adaptTumbleFlow");
        Info << "    adaptTumbleFlow: " << adaptTumbleFlow << endl;
    }
    
    if (tumbleDict.found("procForTumbleAdaptation"))
    {
        procForTumbleAdaptation = readScalar(tumbleDict.lookup("procForTumbleAdaptation"));
        Info << "    procForTumbleAdaptation: " << procForTumbleAdaptation << endl;
        
        if (procForTumbleAdaptation > 1)
        {
            parallelRunForTumbAdapt = true;
            Info << "    Performing adaptation mode in PARALLEL on " << procForTumbleAdaptation << " processors" << endl;
        }
    }
    
    if (tumbleDict.found("useSimplifiedGeometryForTumble"))
    {
        useSimplifiedGeometryForTumble = tumbleDict.lookup<Switch>("useSimplifiedGeometryForTumble");
        Info << "    useSimplifiedGeometryForTumble: " << useSimplifiedGeometryForTumble << endl;
    }
    
    if (tumbleDict.found("originalDecomposeParDict"))
    {
        originalDecomposeParDict = tumbleDict.lookup<Switch>("originalDecomposeParDict");
        Info << "    originalDecomposeParDict: " << originalDecomposeParDict << endl;
    }
    
    //Turbulence
    if (tumbleDict.found("turbulenceFromStabilization"))
    {
        turbulenceFromStabilization = tumbleDict.lookup<Switch>("turbulenceFromStabilization");
        Info << "    turbulenceFromStabilization: " << turbulenceFromStabilization << endl;
    }
    
    isTumble = true;
}

Switch orthogonalFlowDecomposition(false);
if (engineGeometry.found("orthogonalFlowDecomposition"))
{
    orthogonalFlowDecomposition = engineGeometry.lookup<Switch>("orthogonalFlowDecomposition");
}

Switch zeroVelInCrevices(false);
if (engineGeometry.found("zeroVelInCrevices"))
{
    zeroVelInCrevices = engineGeometry.lookup<Switch>("zeroVelInCrevices");
}

Switch saveSingleComponentsOfVelocityField(engineGeometry.lookupOrDefault("saveSingleComponentsOfVelocityField", false));
Info << "saveSingleComponentsOfVelocityField: " << saveSingleComponentsOfVelocityField << endl;

List<word> headPatches(engineGeometry.lookupOrDefault("headPatches", List<word>()));
if (engineGeometry.found("headPatches"))
{
    Info << "headPatches: " << headPatches << endl;
}
else
{
    headPatches.append(word("cylinderHead"));
}

List<word> pistonPatches(engineGeometry.lookupOrDefault("pistonPatches", List<word>()));
if (engineGeometry.found("pistonPatches"))
{
    Info << "pistonPatches: " << pistonPatches << endl;
}
else
{
    pistonPatches.append(word("piston"));
}

// Piston flow field:
Switch applyPistonFlowField(engineGeometry.lookupOrDefault("applyPistonFlowField", true));
Info << "applyPistonFlowField: " << applyPistonFlowField << endl;

//Turbulence parameters:
scalar Cup = 0.0;
scalar CL = 0.0;
if(!args.optionFound("noTurb"))
{
    Cup = readScalar(engineGeometry.lookup("Cup"));
    CL = readScalar(engineGeometry.lookup("CL"));
}

Switch upFromMeanFlowSpeed(false);
if (engineGeometry.found("upFromMeanFlowSpeed"))
{
    upFromMeanFlowSpeed = engineGeometry.lookup<Switch>("upFromMeanFlowSpeed");
    Info << "upFromMeanFlowSpeed: " << upFromMeanFlowSpeed << endl;
}

//Switch to preserve initial kinetic energy (in case of non-centered vortex)
Switch rescaleKineticEnergy(false);
if (engineGeometry.found("rescaleKineticEnergy"))
{
    rescaleKineticEnergy = engineGeometry.lookup<Switch>("rescaleKineticEnergy");
    Info << "rescaleKineticEnergy: " << rescaleKineticEnergy << endl;
}

// =================================================================== //

Info<< "Reading field U\n" << endl;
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

// =================================================================== //
// Parameters for piston flow field:

scalar maxZPiston = -GREAT;
forAll(pistonPatches, patchi)
{
    word patchName = pistonPatches[patchi];
    label patchID = mesh.boundaryMesh().findPatchID(patchName);
    maxZPiston = max(mesh.boundary()[patchID].patch().localPoints()).z();
}

label linerPatchID = mesh.boundaryMesh().findPatchID("liner");
scalar maxZLiner = -GREAT;
maxZLiner = max(mesh.boundary()[linerPatchID].patch().localPoints()).z();

volVectorField Upist
(
    IOobject
    (
        "Upist",
     runTime.timeName(),
     mesh,
     IOobject::NO_READ,
     IOobject::NO_WRITE
    ),
 mesh,
 dimensionedVector("zero", dimensionSet(0, 1, -1, 0, 0, 0, 0), vector(0.0, 0.0, 0.0))
);

// =================================================================== //

vector zT = swirlAxis;
vector yT = vector(0, zT.z(), -zT.y());
vector xT = vector
(
    zT.y()*zT.y() + zT.z()*zT.z(),
    -zT.x()*zT.y(),
    -zT.x()*zT.z()
);

// if swirl is around (1, 0, 0) we have to find another transformation
if (mag(yT) < SMALL)
{
    yT = vector(zT.y(), -zT.x(), 0);
    xT = vector(-zT.x()*zT.z(), -zT.y()*zT.z(), zT.x()*zT.x() + zT.y()*zT.y());
}

//swirlAxis doesn't have to be of unit length.
xT /= mag(xT);
yT /= mag(yT);
zT /= mag(zT);

// =================================================================== //

#include "createFieldsForTumble.H"
