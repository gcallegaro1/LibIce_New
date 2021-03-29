/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2005-2007 Tommaso Lucchini
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

*/
// ------------------------------------------------------------------------- //

#include "pistonLayerGraded.H"
#include "engineTime.H"
#include "gradingLayerAdditionRemoval.H"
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
#include "cyclicFvPatch.H"
#include "symmetryFvPatch.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(pistonLayerGraded, 0);
    addToRunTimeSelectionTable(engineTopoChangerMesh, pistonLayerGraded, IOobject);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::pistonLayerGraded::makeLayersLive()
{
    const polyTopoChanger& topoChanges = topoChanger_;

    // Enable layering
    forAll (topoChanges, modI)
    {
        if (typeid(topoChanges[modI]) == typeid(gradingLayerAdditionRemoval))
        {
            topoChanges[modI].enable();
        }
        else
        {
            FatalErrorIn("void Foam::pistonLayerGraded::makeLayersLive()")
                << "Don't know what to do with mesh modifier "
                << modI << " of type " << topoChanges[modI].type()
                << abort(FatalError);
        }
    }
}


void Foam::pistonLayerGraded::checkAndCalculate()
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
        FatalErrorIn("Foam::pistonLayerGraded::checkAndCalculate()")
            << " : cannot find piston patch"
            << abort(FatalError);
    }

    if (!foundLiner)
    {
        FatalErrorIn("Foam::pistonLayerGraded::checkAndCalculate()")
            << " : cannot find liner patch"
            << abort(FatalError);
    }

    if (!foundCylinderHead)
    {
        FatalErrorIn("Foam::pistonLayerGraded::checkAndCalculate()")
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

void Foam::pistonLayerGraded::setVirtualPistonPosition()
{

    label pistonFaceIndex = faceZones().findZoneID("pistonLayerFaces");

    bool foundPistonFace = (pistonFaceIndex != -1);

    if(!foundPistonFace)
    {
        FatalErrorIn("Foam::pistonLayerGraded::setVirtualPistonPosition()")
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
            virtualPistonPosition() = max(virtualPistonPosition(), points()[f[j]].z());
        }
    }

    reduce(virtualPistonPosition(), maxOp<scalar>());

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::pistonLayerGraded::pistonLayerGraded
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io, addZonesAndMods),
    piston_(*this, engTime().engineDict().subDict("piston")),
    deformSwitch_(readScalar(engTime().engineDict().lookup("deformAngle"))),
    headPointsSetName_(engTime().engineDict().lookup("headPointsSetName")),
    pistonPosition_(-GREAT),
    virtualPistonPosition_(-GREAT),
    deckHeight_(GREAT),
    scalePoints_(engTime().engineDict().lookup("scalePoints")),
    movePointsBelowPiston_(false),
    fixCyclicPoints_(false),
    expansionAngle_(-GREAT),
    fixSymmetryPoints_(false),
    symmetryRadius_(0)
{


    if(engTime().engineDict().found("movePointsBelowPiston"))
    {
        movePointsBelowPiston_ = Switch(engTime().engineDict().lookup("movePointsBelowPiston"));
    }

    if(engTime().engineDict().found("fixCyclicPoints"))
    {
        fixCyclicPoints_ = Switch(engTime().engineDict().lookup("fixCyclicPoints"));
    }

    if(engTime().engineDict().found("fixSymmetryPoints"))
    {
        fixSymmetryPoints_ = Switch(engTime().engineDict().lookup("fixSymmetryPoints"));
        symmetryRadius_ = readScalar(engTime().engineDict().lookup("symmetryRadius"));
    }

    if(engTime().engineDict().found("expansionAngle"))
    {
        expansionAngle_ = readScalar(engTime().engineDict().lookup("expansionAngle"));    
    }

    if(addZonesAndMods)
    {
        Pout << "add zones and modifiers" << endl;
        addZonesAndModifiers();
    }
    else
    {
        Pout << "add mesh zones" << endl;
        addMeshZones();
    }
    setVirtualPistonPosition();

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::pistonLayerGraded::~pistonLayerGraded()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::pistonLayerGraded::update()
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
    virtualPistonPosition() += deltaZ;

    // Find piston mesh modifier
    const label pistonLayerGradedID =
        topoChanger_.findModifierID("pistonLayer");

    const gradingLayerAdditionRemoval& pistonLayerGradeds =
        dynamicCast<const gradingLayerAdditionRemoval>
        (
            topoChanger_[pistonLayerGradedID]
        );

    bool realDeformation = deformation();

    pointField oldPoints = points();

    if (realDeformation)
    {
        // Disable layer addition
        Info << "Mesh deformation mode" << endl;
        topoChanger_[pistonLayerGradedID].disable();
    }
    else
    {
        // Enable layer addition
        Info << "Piston layering mode" << endl;
        topoChanger_[pistonLayerGradedID].enable();
    }

    scalar minLayerThickness = pistonLayerGradeds.minLayerThickness();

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
//        setV0();
//        resetMotion();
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

    // Whether point displacement is by scaling
    boolList scaleDisp(nPoints(), true);
    label nScaled = nPoints();
    List<bool> pistonPoint(newPoints.size(), false);
    List<bool> headPoint(newPoints.size(), false);
    List<bool> pistonBelowPoint(newPoints.size(), false);

    forAll(pistonPoints, i)
    {
        label pointI = pistonPoints[i];
        pistonPoint[pointI] = true;
        point& p = newPoints[pointI];

        if (p.z() < pistonPosition() - 1.0e-6)
        {
            scaleDisp[pointI] = false;
            nScaled--;
        }
    }

    forAll(headPoints, i)
    {
        headPoint[headPoints[i]] = true;
        scaleDisp[headPoints[i]] = false;
        nScaled--;
    }

    forAll(points(), i)
    {
        if(points()[i].z() < pistonPosition() && !pistonPoint[i])
        {
            scaleDisp[i] = false;
            pistonBelowPoint[i] = true;
        }
    }

    if (realDeformation && scalePoints_)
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
                if (!headPoint[pointI] && !pistonBelowPoint[pointI])
                {
                    p.z() += deltaZ;
                }
            }
        }

        // TOMMASO, 9/12/2008, mesh refinement

        forAll(points(), i)
        {
            if(!pistonPoint[i] && movePointsBelowPiston_ && newPoints[i].z() < pistonPosition())
            {
                point& p = newPoints[i];
                p.z() += deltaZ;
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
        // TOMMASO, 9/12/2008, mesh refinement
        forAll(points(), i)
        {
            if(!pistonPoint[i] && movePointsBelowPiston_ && newPoints[i].z() < pistonPosition())
            {
                point& p = newPoints[i];
                p.z() += deltaZ;
                pistonBelowPoint[i] = true;
            }
        }

        // NN! fix. only needed for compression
        if (deltaZ > 0.0 && scalePoints_)
        {

            // check if piston-points have moved beyond the layer above
            forAll(newPoints, i)
            {
                if (!pistonPoint[i] && !pistonBelowPoint[i])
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

/*
    if(fixCyclicPoints_)
    {

        word masterPatch(engTime().engineDict().lookup("masterPatch"));
        word slavePatch(engTime().engineDict().lookup("slavePatch"));

        pointField newPoints = points();

        label slaveIndex = boundary().findPatchID(slavePatch);
        label masterIndex = boundary().findPatchID(masterPatch);

        labelList slavePoints(boundaryMesh()[slaveIndex].meshPoints());
        labelList masterPoints(boundaryMesh()[masterIndex].meshPoints());

        labelList closestSlavePoints(slavePoints.size(), -1);

        forAll(slavePoints, kk)
        {
            scalar minDist = GREAT;
            point pSlave = points()[slavePoints[kk]];

            point closestPoint(vector::zero);

            forAll(masterPoints, jj)
            {
                point pMaster = points()[masterPoints[jj]];
                pMaster.y() *= -1.0;

                scalar curDist = mag(pSlave - pMaster);

                if(curDist < minDist)
                {
                    minDist = curDist;
                    closestSlavePoints[kk] = masterPoints[jj];
                    closestPoint = pMaster;
                }
            }
        }

        forAll(closestSlavePoints, kk)
        {
            point p = newPoints[closestSlavePoints[kk]];
            p.y() *= -1;
            newPoints[slavePoints[kk]] = p;
        }

        movePoints(newPoints);
        
    }
    
    if(fixSymmetryPoints_)
    {
        
        scalar maxDelta = -GREAT;
        label symmetryPatchIndex = -1;

        forAll(boundary(), patchi)
        {
            if(isA<symmetryFvPatch>(boundary()[patchi]))
            {
                symmetryPatchIndex = patchi;
            }    
        }
        
        pointField newPoints = points();        

        labelList symmetryPoints(boundaryMesh()[symmetryPatchIndex].meshPoints());
        
        forAll(symmetryPoints, kk)
        {
            label curPointIndex = symmetryPoints[kk];
            point p = newPoints[curPointIndex];
            vector r = (p - vector(0, 0, p.z()));
            vector symmRadVec = r/mag(r)*symmetryRadius_; 
            vector delta = symmRadVec - r;
            if(mag(delta) > maxDelta)
            {
                maxDelta = mag(delta);            
            }
            newPoints[curPointIndex] += delta;
        }
        movePoints(newPoints);
        reduce(maxDelta, maxOp<scalar>()); 
        Info << "max delta symm = " << maxDelta << endl;
        
    }

*/

    pistonPosition() += deltaZ;
    scalar pistonSpeed = deltaZ/engTime().deltaT().value();

    Info<< "clearance: " << deckHeight() - pistonPosition() << nl
        << "Piston speed = " << pistonSpeed << " m/s" << endl;

    Info << "Total cylinder volume at CA " << engTime().timeName() << " = " <<
    sum(V()) <<
    endl;

    return localMorphing;

}

// ************************************************************************* //
