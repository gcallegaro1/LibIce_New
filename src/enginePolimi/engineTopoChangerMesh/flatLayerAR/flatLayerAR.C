// The FOAM Project // File: flatLayerAR.C
/*
-------------------------------------------------------------------------------
 =========         | Class Implementation
 \\      /         |
  \\    /          | Name:   flatLayerAR
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
DESCRIPTION

AUTHOR

-------------------------------------------------------------------------------
*/

#include "flatLayerAR.H"
#include "engineTime.H"
#include "layerAdditionRemoval.H"
#include "pointField.H"
#include "mapPolyMesh.H"
#include "polyTopoChange.H"
#include "addToRunTimeSelectionTable.H"
#include "GeometricField.H"
#include "volMesh.H"
#include "fvPatchField.H"
#include "volPointInterpolation.H"
#include "fvcMeshPhi.H"
#include "fvcVolumeIntegrate.H"
#include "surfaceFields.H"
#include "surfaceInterpolate.H"
#include "HashSet.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(flatLayerAR, 0);
    addToRunTimeSelectionTable(engineTopoChangerMesh, flatLayerAR, IOobject);
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::flatLayerAR::makeLayersLive()
{
    const polyTopoChanger& topoChanges = topoChanger_;

    // Enable layering
    forAll (topoChanges, modI)
    {
        if (typeid(topoChanges[modI]) == typeid(layerAdditionRemoval))
        {
            topoChanges[modI].enable();
        }
        else
        {
            FatalErrorIn("void Foam::flatLayerAR::makeLayersLive()")
                << "Don't know what to do with mesh modifier "
                << modI << " of type " << topoChanges[modI].type()
                << abort(FatalError);
        }
    }
}

void Foam::flatLayerAR::checkAndCalculate()
{
    label pistonIndex = -1;
    bool foundPiston = false;

    label linerIndex = -1;
    bool foundLiner = false;

    label cylinderHeadIndex = -1;
    bool foundCylinderHead = false;

    forAll(boundary(), i)
    {
        Info << boundary()[i].name() << endl;
        if (boundary()[i].name() == "piston")
        {
            pistonIndex = i;
            foundPiston = true;
        }
        else if (boundary()[i].name() == "liner")
        {
            linerIndex = i;
            foundLiner = true;
        }
        else if (boundary()[i].name() == "cylinderHead")
        {
            cylinderHeadIndex = i;
            foundCylinderHead = true;
        }
    }

    reduce(foundPiston, orOp<bool>());
    reduce(foundLiner, orOp<bool>());
    reduce(foundCylinderHead, orOp<bool>());

    if (!foundPiston)
    {
        FatalErrorIn("Foam::flatLayerAR::checkAndCalculate()")
            << " : cannot find piston patch"
            << abort(FatalError);
    }

    if (!foundLiner)
    {
        FatalErrorIn("Foam::flatLayerAR::checkAndCalculate()")
            << " : cannot find liner patch"
            << abort(FatalError);
    }

    if (!foundCylinderHead)
    {
        FatalErrorIn("Foam::flatLayerAR::checkAndCalculate()")
            << " : cannot find cylinderHead patch"
            << exit(FatalError);
    }

    {

        if (linerIndex != -1)
        {
            pistonPosition() =
                max(boundary()[pistonIndex].patch().localPoints()).z();
                
        }

        reduce(pistonPosition(), maxOp<scalar>());

        if (cylinderHeadIndex != -1)
        {
            deckHeight() = min
            (
                boundary()[cylinderHeadIndex].patch().localPoints()
            ).z();
        }

        reduce(deckHeight(), minOp<scalar>());

        Info<< "deckHeight: " << deckHeight() << nl
            << "piston position: " << pistonPosition() << endl;
    }
}

void Foam::flatLayerAR::setVirtualPistonPosition()
{

    label pistonFaceIndex = faceZones().findZoneID("pistonLayerFaces");

    bool foundPistonFace = (pistonFaceIndex != -1);

    if(!foundPistonFace)
    {
        FatalErrorIn("Foam::flatLayerAR::setVirtualPistonPosition()")
            << " : cannot find the pistonLayerFaces"
            << exit(FatalError);
    }

    const labelList& pistonFaces = faceZones()[pistonFaceIndex];
    forAll(pistonFaces, i)
    {
        const face& f = faces()[pistonFaces[i]];

        // should loop over facepoints...
        forAll(f, j)
        {
            virtualPistonPosition() =
                Foam::max(virtualPistonPosition(), points()[f[j]].z());
        }
    }

    reduce(virtualPistonPosition(), maxOp<scalar>());

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::flatLayerAR::flatLayerAR
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    piston_(*this, engTime().engineDict().subDict("piston")),
    deformSwitch_(readScalar(engTime().engineDict().lookup("deformAngle"))),
    delta_(readScalar(engTime().engineDict().lookup("delta"))),
    offSet_(readScalar(engTime().engineDict().lookup("offSet"))),
    pistonPosition_(-GREAT),
    virtualPistonPosition_(-GREAT),
    deckHeight_(GREAT)
{
    if(addZonesAndMods)
    {
        addZonesAndModifiers();
    }
    else
    {
        addMeshZones();
    }
    setVirtualPistonPosition();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::flatLayerAR::~flatLayerAR()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::flatLayerAR::update()
{

    if (engTime().foundObject<surfaceScalarField>("phi"))
    {
        surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

        const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

        const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

        if (moving())
        {
            phi += fvc::interpolate(rho)*fvc::meshPhi(rho, U);
        }
    }

    label oldCellSize = cells().size();

    scalar deltaZ = engTime().pistonDisplacement().value();
    Info<< "deltaZ = " << deltaZ << " Piston at:" << pistonPosition()
        << endl;

    // Find piston mesh modifier
    const label pistonLayerID =
        topoChanger_.findModifierID("pistonLayer");

    const layerAdditionRemoval& pistonLayers =
        dynamicCast<const layerAdditionRemoval>
        (
            topoChanger_[pistonLayerID]
        );

    bool realDeformation = deformation();

    pointField oldPoints = points();

    if (realDeformation)
    {
        // Disable layer addition
        Info << "Mesh deformation mode" << endl;
        topoChanger_[pistonLayerID].disable();
    }
    else
    {

        // Enable layer addition
        Info << "Piston layering mode" << endl;
        topoChanger_[pistonLayerID].enable();
    }

    scalar minLayerThickness = pistonLayers.minLayerThickness();

    autoPtr<mapPolyMesh> topoChangeMap = topoChanger_.changeMesh(false);

    pointField newPoints = points();

    bool localMorphing = topoChangeMap.valid();

    reduce(localMorphing, orOp<bool>());

    if (localMorphing)
    {
        if (topoChangeMap().hasMotionPoints())
        {
            movePoints(topoChangeMap().preMotionPoints());
            newPoints = topoChangeMap().preMotionPoints();
        }
    }

    label newCellSize = cells().size();

    bool refined = false;
    if(newCellSize > oldCellSize)
    {
        refined = true;
    }

    Info << "virtualPistonPosition = " << virtualPistonPosition()
    << ", deckHeight = " << deckHeight() << endl;

    // Mesh in three parts:
    // - pistonPoints - move with deltaZ
    // - headPoints - do not move

    const pointZoneMesh& pZones = pointZones();
    label headPtsIndex = pZones.findZoneID("headPoints");
    label pistonPtsIndex = pZones.findZoneID("pistonPoints");
    const labelList& pistonPoints = pZones[pistonPtsIndex];
    const labelList& headPoints = pZones[headPtsIndex];


    Info << "zones" << endl;

    // Whether point displacement is by scaling
    boolList scaleDisp(nPoints(), true);
    label nScaled = nPoints();
    List<bool> pistonPoint(newPoints.size(), false);
    List<bool> headPoint(newPoints.size(), false);
    
    forAll(pistonPoints, i)
    {
        label pointI = pistonPoints[i];
        pistonPoint[pointI] = true;
        point& p = newPoints[pointI];
        
        if (p.z() < pistonPosition() - 1.0e-6)
        {
            if(realDeformation)
            {              
                scaleDisp[pointI] = false;
            }
            nScaled--;
        }
    }

    forAll(headPoints, i)
    {
        headPoint[headPoints[i]] = true;
        scaleDisp[headPoints[i]] = false;
        nScaled--;
    }

    if (realDeformation)
    {

        forAll(scaleDisp, pointI)
        {
            point& p = newPoints[pointI];

            if (scaleDisp[pointI])
            {
                p.z() +=
                    deltaZ
                  * (deckHeight() - p.z())/(deckHeight() - pistonPosition());
            }
            else
            {
                if (!headPoint[pointI])
                {
                    p.z() += deltaZ;
                }
            }
            
            
        }
    }
    else
    {

        // Always move piston
        scalar pistonTopZ = -GREAT;
        forAll(pistonPoints, i)
        {
            point& p = newPoints[pistonPoints[i]];
            p.z() += deltaZ;
            pistonTopZ = max(pistonTopZ, p.z());
        }

        // NN! fix. only needed for compression
        if (deltaZ > 0.0)
        {
            // check if piston-points have moved beyond the layer above
            forAll(newPoints, i)
            {
                if (!pistonPoint[i])
                {
                    if (virtualPistonPosition() > newPoints[i].z())
                    {
                        newPoints[i].z() = pistonTopZ + 0.9*minLayerThickness;
                    }
                }
            }
        }
    }

    if(localMorphing)
    {

        const labelList& faceMap = topoChangeMap().faceMap();
        //const labelList& reversePointMap = topoChangeMap().reversePointMap();
        const labelList& reverseFaceMap = topoChangeMap().reverseFaceMap();

        if(this->foundObject<surfaceScalarField>("phi"))
        {

            surfaceScalarField& phi = const_cast<surfaceScalarField&>
            (
                this->lookupObject<surfaceScalarField>("phi")
            );

            const volScalarField& rho = const_cast<volScalarField&>
            (
                this->lookupObject<volScalarField>("rho")
            );
            const volVectorField& U = const_cast<volVectorField&>
            (
                this->lookupObject<volVectorField>("U")
            );  

            const surfaceScalarField phiU
            (
                fvc::interpolate(rho*U)
              & Sf()
            );

            surfaceScalarField::Boundary& phib = phi.boundaryFieldRef();

            if(refined)
            {
    
                label nMasterFaces = 0;
                forAll(faceMap, faceI)
                {
                    label oldFaceI = faceMap[faceI];
    
                    if (oldFaceI >= 0)
                    {
                        label masterFaceI = reverseFaceMap[oldFaceI];

                        if (masterFaceI < 0)
                        {
                            FatalErrorIn
                            (
                                "dynamicRefineFvMesh::refine(const labelList&)"
                            )   << "Problem: should not have removed faces"
                                << " when refining."
                                << nl << "face:" << faceI << abort(FatalError);
                        }
                        else if (masterFaceI != faceI)
                        {
                            nMasterFaces++;
                        }
                    }
                }

                labelHashSet masterFaces(nMasterFaces);

                forAll(faceMap, faceI)
                {
                    label oldFaceI = faceMap[faceI];

                    if (oldFaceI >= 0)
                    {
                        label masterFaceI = reverseFaceMap[oldFaceI];

                        if (masterFaceI < 0)
                        {
                            FatalErrorIn
                            (
                                "dynamicRefineFvMesh::refine(const labelList&)"
                            )   << "Problem: should not have removed faces"
                                << " when refining."
                                << nl << "face:" << faceI << abort(FatalError);
                        }
                        else if (masterFaceI != faceI)
                        {
                            masterFaces.insert(masterFaceI);
                            nMasterFaces++;
                        }
                    }
                }


                // Recalculate new internal faces.
                for (label faceI = 0; faceI < nInternalFaces(); faceI++)
                {
                    label oldFaceI = faceMap[faceI];

                    if (oldFaceI == -1)
                    {
                        // Inflated/appended
                        phi[faceI] = phiU[faceI];
                    }
                    else if (reverseFaceMap[oldFaceI] != faceI)
                    {
                        // face-from-masterface
                        phi[faceI] = phiU[faceI];
                    }
                }
                
                

                // Recalculate new boundary faces.
                forAll(phi.boundaryField(), patchI)
                {
                    //fvsPatchScalarField& patchPhi = phi.boundaryFieldRef()[patchI];
                    fvsPatchScalarField& patchPhi = phib[patchI];
                    const fvsPatchScalarField& patchPhiU =
                        phiU.boundaryField()[patchI];

                    label faceI = patchPhi.patch().start();

                    forAll(patchPhi, i)
                    {
                        label oldFaceI = faceMap[faceI];

                        if (oldFaceI == -1)
                        {
                            // Inflated/appended
                            patchPhi[i] = patchPhiU[i];
                        }
                        else if (reverseFaceMap[oldFaceI] != faceI)
                        {
                            // face-from-masterface
                            patchPhi[i] = patchPhiU[i];
                        }

                        faceI++;
                    }
                }

                // Update master faces
                forAllConstIter(labelHashSet, masterFaces, iter)
                {
                    label faceI = iter.key();

                    if (isInternalFace(faceI))
                    {
                        phi[faceI] = phiU[faceI];
                    }
                    else
                    {
                        label patchI = boundaryMesh().whichPatch(faceI);
                        label i = faceI - boundaryMesh()[patchI].start();

                        const fvsPatchScalarField& patchPhiU =
                            phiU.boundaryField()[patchI];

                        //fvsPatchScalarField& patchPhi =
                        //    phi.boundaryFieldRef()[patchI];

                        fvsPatchScalarField& patchPhi = phib[patchI];

                        if (patchPhi.size() > 0)
                        {
                            patchPhi[i] = patchPhiU[i];
                        }
                    }
                }
            }
            else //(!refined)
            {

    //            phi = fvc::interpolate(rho*U) & Sf();

                for(label faceI = 0; faceI < faces().size(); faceI++)
                {

                    if (reverseFaceMap[faceI] > 0)
                    {

                            if (isInternalFace(faceI))
                            {
                                phi[faceI] = phiU[faceI];
                            }
                            else
                            {
                                label patchI = boundaryMesh().whichPatch(faceI);
                                label i = faceI - boundaryMesh()[patchI].start();

                                const fvsPatchScalarField& patchPhiU =
                                    phiU.boundaryField()[patchI];

                                //fvsPatchScalarField& patchPhi =
                                //    phi.boundaryFieldRef()[patchI];
                                
                                fvsPatchScalarField& patchPhi = phib[patchI];

                                patchPhi[i] = patchPhiU[i];
                            }
                    }
                }

            }

        }

        if (engTime().foundObject<surfaceScalarField>("phi"))
        {
            surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

            const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

            const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

            movePoints(newPoints);

            if(moving())
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            movePoints(newPoints);
        }


    }
    else
    {
        if (engTime().foundObject<surfaceScalarField>("phi"))
        {
            surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

            const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

            const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

            movePoints(newPoints);

            if(moving())
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            movePoints(newPoints);
        }

    }


    virtualPistonPosition() += deltaZ;

    pistonPosition() += deltaZ;
    scalar pistonSpeed = deltaZ/engTime().deltaT().value();

    Info<< "clearance: " << deckHeight() - pistonPosition() << nl
        << "Piston speed = " << pistonSpeed << " m/s" << endl;

    Info << "Total cylinder volume at CA " << engTime().timeName() << " = " <<
    sum(V()) << endl;

    return localMorphing;

}

void Foam::flatLayerAR::setBoundaryVelocity(volVectorField& U)
{}

// ************************************************************************* //
