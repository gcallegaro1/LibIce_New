Info << "Creating fields for tumble" << endl << endl;

// =================================================================== //
//Read control parameters
Info << "Loading control parameters" << endl;
dimensionedScalar tumbleRPMRatio = tumbleDict.lookup("rpmRatio");
scalar tumbleTol = tumbleDict.lookup<scalar>("tolerance");

Info << "rpmRatio: " << tumbleRPMRatio << endl;
Info << "tolerance (distance from tumble plane): " << tumbleTol << endl;
Info << endl;

dictionary initializationDict = tumbleDict.subDict("flowInitialization");
dictionary adaptationDict = tumbleDict.subDict("flowAdaptation");

// =================================================================== //
// Reference frame
Info << "Creating reference frame for tumble" << endl;

vector swirlCenter = geometryDict.lookup("center");
vector swirlAxis = geometryDict.subDict("axes").lookup("swirl");
vector tumbleAxis = geometryDict.subDict("axes").lookup("tumble");

Info << "center: " << swirlCenter << endl;
Info << "swirl axis: " << swirlAxis << endl;
Info << "tumble axis: " << tumbleAxis << endl;
Info << endl;

// Tumble axes
vector zTtum = tumbleAxis;
vector yTtum = swirlAxis;
vector xTtum = -(zTtum ^ yTtum);

xTtum /= mag(xTtum);
yTtum /= mag(yTtum);
zTtum /= mag(zTtum);

// Swirl axes
vector zT = swirlAxis;
vector xT = tumbleAxis;
vector yT = (zT ^ xT);

xT /= mag(xT);
yT /= mag(yT);
zT /= mag(zT);

// =================================================================== //
// Creating transformed meshes in swirl reference frame
Pair<vector> xySwirl(xT,yT);                    //Swirl reference frame
Pair<vector> XY(vector(1,0,0), vector(0,1,0));  //Global reference frame

Foam::fvMesh meshForSwirl
(
    Foam::IOobject
    (
        Foam::fvMesh::defaultRegion,
        runTime.timeName(),
        runTime,
        Foam::IOobject::MUST_READ
    )
);

globToLoc(meshForSwirl, XY, xySwirl, swirlCenter);

// =================================================================== //
//Tumble center
// Min z: mean z coordinate of the piston patches
Info << "Computing min/max z of chamber (local reference frame)" << endl;

List<scalar> chamberRange{GREAT, -GREAT};

// Computing piston reference z coordinate
{
    scalar pistonReference = geometryDict.lookup<scalar>("pistonReference");
    List<word> pistonPatches = geometryDict.lookup("pistonPatches");

    Foam::List<scalar> pistonRange{GREAT, -GREAT};
    forAll(pistonPatches, patchi)
    {
        word patchName = pistonPatches[patchi];
        label patchID = meshForSwirl.boundaryMesh().findPatchID(patchName);
        
        pistonRange[0] = min(pistonRange[0], min(meshForSwirl.boundary()[patchID].Cf().component(vector::Z)));
        pistonRange[1] = max(pistonRange[1], max(meshForSwirl.boundary()[patchID].Cf().component(vector::Z)));
    }
    chamberRange[0] = pistonRange[0] + pistonReference*(pistonRange[1] - pistonRange[0]);

    Info << "piston z range: ("<< pistonRange[0] << ", " << pistonRange[1] << ")" << endl;
    Info << "piston relative reference: " << pistonReference << endl;
    Info << "piston reference z: " << chamberRange[0] << endl;
}

// Chamber z reference coordinate
chamberRange[1] = geometryDict.lookup<scalar>("maxZHead");
Info << "head reference z: " << chamberRange[1] << endl;
Info << endl;

// Compute tumble center from inscribed elliple
Info << "Computing tumble center from inscribed elliple" << endl;
scalar pentroofAngle = geometryDict.lookup<scalar>("pentroofAngle");
Info << "head pentroof angle: " << pentroofAngle << endl;

// Parameters for imposing tumble center
SquareMatrix<scalar> Lambda1(3,0.0); 
SquareMatrix<scalar> Lambda2(3,0.0); 
SquareMatrix<scalar> R1(3,0.0); 
SquareMatrix<scalar> R2(3,0.0);
SquareMatrix<scalar> Gamma(3,0.0);

const vector2D origTumbleCenter = tumbleDict.lookupOrDefault("tumbleCenter",vector2D::zero);
Info << "Tumble center position (relative to chamber center): " << origTumbleCenter << endl;

vector tumbleCenter;//{0.0, origTumbleCenter[0], origTumbleCenter[1]};    //Referred in the absolute reference frame
scalar tumble_baRatio = 0.0;
List<scalar> ellParam(3,0.0);

{
    //Computation in local reference frame
    ellParam = solveEllipse(chamberRange[1], chamberRange[0], cylinderRadius, pentroofAngle);
    
    tumble_baRatio = ellParam[1]/ellParam[0];
    vector chamberCenter{0., 0., ellParam[2]};

    tumbleCenter += chamberCenter;
    
    Info << "   tumble center (relative): " << tumbleCenter << nl;
    
    //Move to global reference frame
    tumbleCenter = globToLoc(tumbleCenter, xySwirl, XY, -swirlCenter);
    
    Info << "   tumble center (absolute): " << tumbleCenter << nl << nl;
}

// =================================================================== //
// Create mesh in tumble reference frame:
Pair<vector> xyTumb(xTtum,yTtum);                    //Tumble reference frame

Foam::fvMesh meshForTumble
(
    Foam::IOobject
    (
        Foam::fvMesh::defaultRegion,
        runTime.timeName(),
        runTime,
        Foam::IOobject::MUST_READ
    )
);

globToLoc(meshForTumble, XY, xyTumb, tumbleCenter);