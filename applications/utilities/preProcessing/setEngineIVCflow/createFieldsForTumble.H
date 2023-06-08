volVectorField Utum
(
    IOobject
    (
        "Utum",
     runTime.timeName(),
     mesh,
     IOobject::NO_READ,
     IOobject::NO_WRITE
    ),
 mesh,
 dimensionedVector("zero", dimensionSet(0, 1, -1, 0, 0, 0, 0), vector(0.0, 0.0, 0.0))
);

volVectorField Usw
(
    IOobject
    (
        "Usw",
     runTime.timeName(),
     mesh,
     IOobject::NO_READ,
     IOobject::NO_WRITE
    ),
 mesh,
 dimensionedVector("zero", dimensionSet(0, 1, -1, 0, 0, 0, 0), vector(0.0, 0.0, 0.0))
);

volVectorField Uctum
(
    IOobject
    (
        "Uctum",
     runTime.timeName(),
     mesh,
     IOobject::NO_READ,
     IOobject::NO_WRITE
    ),
 mesh,
 dimensionedVector("zero", dimensionSet(0, 1, -1, 0, 0, 0, 0), vector(0.0, 0.0, 0.0))
);

// =================================================================== //

scalar A(0.0);
scalar B(0.0);

volScalarField PhiX
(
    IOobject
    (
        "PhiX",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.0)
);

volScalarField PhiY(PhiX);

// =================================================================== //


// =================================================================== //
Info << "Computing shape parameters for tumble-flow initialization" << endl;

//TODO: correggere la z con quella lungo asse di swirl, non è detto sia la z globale

scalar maxZliner = -GREAT;
scalar minZpiston = GREAT;
scalar maxZhead = -GREAT;
if (useSimplifiedGeometryForTumble)
{
    word patchName = "liner";
    label patchID = mesh.boundaryMesh().findPatchID(patchName);
    
    forAll(mesh.boundaryMesh()[patchID], facei)
    {
        vector cFacei = mesh.boundary()[patchID].Cf()[facei];
        maxZliner = max(maxZliner, cFacei.z());
    }
    
    forAll(pistonPatches, patchi)
    {
        word patchName = pistonPatches[patchi];
        label patchID = mesh.boundaryMesh().findPatchID(patchName);
        
        forAll(mesh.boundaryMesh()[patchID], facei)
        {
            vector cFacei = mesh.boundary()[patchID].Cf()[facei];
            minZpiston = min(minZpiston, cFacei.z());
        }
    }
    
    forAll(headPatches, patchi)
    {
        word patchName = headPatches[patchi];
        label patchID = mesh.boundaryMesh().findPatchID(patchName);
        
        forAll(mesh.boundaryMesh()[patchID], facei)
        {
            vector cFacei = mesh.boundary()[patchID].Cf()[facei];
            maxZhead = max(maxZhead, cFacei.z());
        }
    }
}

Info << "maxZliner: " << maxZliner << endl;
Info << "minZpiston: " << minZpiston << endl;
Info << "maxZhead: " << maxZhead << endl;

scalar cylinderRadius = 0.5*bore.value();
scalar pistonRadius = 0.0;
scalar creviceMaxZ = 0.0;
forAll(pistonPatches, patchi)
{
    word patchName = pistonPatches[patchi];
    label patchID = mesh.boundaryMesh().findPatchID(patchName);
    forAll(mesh.boundaryMesh()[patchID], facei)
    {
        vector c = mesh.boundary()[patchID].Cf()[facei];
        scalar r = ::pow(sqr(c.x()) + sqr(c.y()), 0.5);
        if (r >= pistonRadius)
        {
            pistonRadius = r;
            creviceMaxZ = c.z();
        }
    }
}

Info << "pistonRadius: " << pistonRadius << " [mm] " << endl
     << "creviceMaxZ: " << creviceMaxZ << " [mm] "  << endl
     << endl;


// =================================================================== //

vector tumbleCenter(swirlCenter);
if (tumbleCenterOnCylAxis)
{
    tumbleCenter.x() = 0.0;
    tumbleCenter.y() = 0.0;
}

if (tumbleCenterAtChamberCenter)
{
    tumbleCenter.x() = 0.0;
    tumbleCenter.y() = 0.0;
    
    scalar meanZcyl = 0.0;
    scalar totVol = 0.0;
    forAll(mesh.C(), celli)
    {
        vector cCelli = mesh.C()[celli];
        scalar rCelli = ::pow(sqr(cCelli.x()) + sqr(cCelli.y()), 0.5);
        
        if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
        {
            meanZcyl += mesh.C()[celli].z() * mesh.V()[celli];
            totVol += mesh.V()[celli];
        }
    }
    
    tumbleCenter.z() = meanZcyl / totVol;
}
     
vector zTtum = tumbleAxis;
vector yTtum = swirlAxis;
vector xTtum = -(zTtum ^ yTtum);

xTtum /= mag(xTtum);
yTtum /= mag(yTtum);
zTtum /= mag(zTtum);
