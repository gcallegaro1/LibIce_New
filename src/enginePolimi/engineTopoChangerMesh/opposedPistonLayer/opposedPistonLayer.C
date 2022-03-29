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

#include "opposedPistonLayer.H"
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
#include "cyclicFvPatch.H"
#include "symmetryFvPatch.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(opposedPistonLayer, 0);
    addToRunTimeSelectionTable(engineTopoChangerMesh, opposedPistonLayer, IOobject);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::opposedPistonLayer::makeLayersLive()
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
            FatalErrorIn("void Foam::opposedPistonLayer::makeLayersLive()")
                << "Don't know what to do with mesh modifier "
                << modI << " of type " << topoChanges[modI].type()
                << abort(FatalError);
        }
    }
}


void Foam::opposedPistonLayer::checkAndCalculate()
{

    label piston1Index = -1;
    bool foundPiston1 = false;
    
    label piston2Index = -1;
    bool foundPiston2 = false;

    label linerIndex = -1;
    bool foundLiner = false;

    forAll(boundary(), i)
    {
        Info << boundary()[i].name() << endl;
        if (boundary()[i].name() == "piston1")
        {
            piston1Index = i;
            foundPiston1 = true;
        }
        else if (boundary()[i].name() == "piston2")
        {
            piston2Index = i;
            foundPiston2 = true;
        }
        else if (boundary()[i].name() == linerName_)
        {
            linerIndex = i;
            foundLiner = true;
        }
    }

    reduce(foundPiston1, orOp<bool>());
    reduce(foundPiston2, orOp<bool>());
    reduce(foundLiner, orOp<bool>());

    if (!foundPiston1)
    {
        FatalErrorIn("Foam::opposedPistonLayer::checkAndCalculate()")
            << " : cannot find piston 1 patch"
            << abort(FatalError);
    }
    
    if (!foundPiston2)
    {
        FatalErrorIn("Foam::opposedPistonLayer::checkAndCalculate()")
            << " : cannot find piston 2 patch"
            << abort(FatalError);
    }

    if (!foundLiner)
    {
        FatalErrorIn("Foam::opposedPistonLayer::checkAndCalculate()")
            << " : cannot find liner patch"
            << abort(FatalError);
    }

    {
        if (linerIndex != -1)
        {
            piston1Position() =
                max(boundary()[piston1Index].patch().localPoints()).z();
        }
        reduce(piston1Position(), maxOp<scalar>());

        Info << "piston 1 position: " << piston1Position() << endl;
        
        if (linerIndex != -1)
        {
            piston2Position() =
                min(boundary()[piston2Index].patch().localPoints()).z();
        }
        reduce(piston2Position(), minOp<scalar>());

        Info << "piston 2 position: " << piston2Position() << endl;
    }

}

void Foam::opposedPistonLayer::setVirtualPistonPosition()
{

    label piston1FaceIndex = faceZones().findZoneID("piston1LayerFaces");
    label piston2FaceIndex = faceZones().findZoneID("piston2LayerFaces");

    bool foundPiston1Face = (piston1FaceIndex != -1);
    bool foundPiston2Face = (piston2FaceIndex != -1);

    if(!foundPiston1Face)
    {
        FatalErrorIn("Foam::opposedPistonLayer::setVirtualPistonPosition()")
            << " : cannot find the piston1LayerFaces"
            << exit(FatalError);

    }
    
    if(!foundPiston2Face)
    {
        FatalErrorIn("Foam::opposedPistonLayer::setVirtualPistonPosition()")
            << " : cannot find the piston2LayerFaces"
            << exit(FatalError);

    }

    const labelList& piston1Faces = faceZones()[piston1FaceIndex];
    const labelList& piston2Faces = faceZones()[piston2FaceIndex];
    
    forAll(piston1Faces, i)
    {
        const face& f1 = faces()[piston1Faces[i]];

        // should loop over facepoints...
        forAll(f1, j)
        {
            virtualPiston1Position() = max(virtualPiston1Position(), points()[f1[j]].z());
        }
    }

    reduce(virtualPiston1Position(), maxOp<scalar>());
    
    forAll(piston2Faces, i)
    {
        const face& f2 = faces()[piston2Faces[i]];

        // should loop over facepoints...
        forAll(f2, j)
        {
            virtualPiston2Position() = max(virtualPiston2Position(), points()[f2[j]].z());
        }
    }

    reduce(virtualPiston2Position(), maxOp<scalar>());

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::opposedPistonLayer::opposedPistonLayer
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io, addZonesAndMods),
    piston1_(*this, engTime().engineDict().subDict("piston1")),
    piston2_(*this, engTime().engineDict().subDict("piston2")),
    deformSwitch_(readScalar(engTime().engineDict().lookup("deformAngle"))),
    linerName_(engTime().engineDict().lookup("linerName")),
    headPointsSetName_(engTime().engineDict().lookup("headPointsSetName")),
    piston1Position_(-GREAT),
    piston2Position_(-GREAT),
    virtualPiston1Position_(-GREAT),
    virtualPiston2Position_(-GREAT),
    deckHeight_(readScalar(engTime().engineDict().lookup("deckHeight"))),
    scalePoints_(engTime().engineDict().lookup("scalePoints")),
    movePointsBelowPiston_(false),
    fixCyclicPoints_(false),
    expansionAngle_(-GREAT),
    fixSymmetryPoints_(false),
    symmetryRadius_(0),
    simplePistonMeshMovement_(false),
    pistoPositionThres_(0),
    radius_(GREAT),
    xCylCentreCoord_(0),
    yCylCentreCoord_(0),
    frozenTopThres_(0),
    frozenBottomThres_(0),
    deltaPos_(0)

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
    
    if(engTime().engineDict().found("simplePistonMeshMovement"))
    {
        simplePistonMeshMovement_ = Switch(engTime().engineDict().lookup("simplePistonMeshMovement"));
        pistoPositionThres_ = readScalar(engTime().engineDict().lookup("pistoPositionThreshold"));
        radius_ = readScalar(engTime().engineDict().lookup("cylinderRadius"));
    }
    
    if(engTime().engineDict().found("xCylCentreCoordinate"))
    {
        xCylCentreCoord_ = readScalar(engTime().engineDict().lookup("xCylCentreCoordinate"));    
    }
    
    if(engTime().engineDict().found("yCylCentreCoordinate"))
    {
        yCylCentreCoord_ = readScalar(engTime().engineDict().lookup("yCylCentreCoordinate"));    
    }
    
    if(engTime().engineDict().found("frozenTopOffset"))
    {
        frozenTopThres_ = readScalar(engTime().engineDict().lookup("frozenTopOffset"));    
    }
    
    if(engTime().engineDict().found("frozenBottomOffset"))
    {
        frozenBottomThres_ = readScalar(engTime().engineDict().lookup("frozenBottomOffset"));    
    }
    
    if(engTime().engineDict().found("deltaPistonPosition"))
    {
        deltaPos_ = readScalar(engTime().engineDict().lookup("deltaPistonPosition"));    
    }
    
    setVirtualPistonPosition();

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::opposedPistonLayer::~opposedPistonLayer()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::opposedPistonLayer::update()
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

    scalar deltaZ1 = engTime().piston1Displacement().value();
    
    Info<< "deltaZ piston 1 [m] = " << deltaZ1 << ", Piston 1 at [m]: " << piston1Position()
        << endl;
        
    scalar deltaZ2 = engTime().piston2Displacement().value();
    Info<< "deltaZ piston 2 [m] = " << deltaZ2 << ", Piston 2 at [m]: " << piston2Position()
        << endl;    
        
    virtualPiston1Position() += deltaZ1;
    virtualPiston2Position() += deltaZ2;

    // Find pistons mesh modifier
    const label piston1LayerID =
        topoChanger_.findModifierID("piston1Layer");
    const label piston2LayerID =
        topoChanger_.findModifierID("piston2Layer");    
        
    const layerAdditionRemoval& piston1Layers =
        dynamicCast<const layerAdditionRemoval>
        (
            topoChanger_[piston1LayerID]
        );
    const layerAdditionRemoval& piston2Layers =
        dynamicCast<const layerAdditionRemoval>
        (
            topoChanger_[piston2LayerID]
        );    

    bool realDeformation = deformation(); 
        
    bool simplePistonEngineMesh = false;
    scalar maxPistonPos = max(mag(piston1Position()), mag(piston2Position()));
    
    bool frozenTopMovement = false;
    bool frozenBottomMovement = false;
    bool frozenFullMovement = false;
        
    pointField oldPoints = points();
          
    if (simplePistonMeshMovement_ && (maxPistonPos > pistoPositionThres_))
    {
        simplePistonEngineMesh = true;
        
        if (simplePistonEngineMesh && (frozenTopThres_ != 0) && (frozenBottomThres_ == 0)) 
        {
            // SimplePistonEngineMesh approach with frozen top
            Info << "simplePistonEngineMesh mode with frozen top" << endl;
            frozenTopMovement = true;
        }
        else if (simplePistonEngineMesh && (frozenTopThres_ == 0) && (frozenBottomThres_ != 0)) 
        {
            // SimplePistonEngineMesh approach with frozen bottom
            Info << "simplePistonEngineMesh mode with frozen bottom" << endl;
            frozenBottomMovement = true;
        }
        else if (simplePistonEngineMesh && (frozenTopThres_ != 0) && (frozenBottomThres_ != 0)) 
        {
            // SimplePistonEngineMesh approach with frozen top and bottom
            Info << "simplePistonEngineMesh mode with frozen top and bottom" << endl;
            frozenFullMovement = true;
        }
        else if (simplePistonEngineMesh && (frozenTopThres_ == 0) && (frozenBottomThres_ == 0)) 
        {
            // SimplePistonEngineMesh approach
            Info << "simplePistonEngineMesh mode" << endl;
        }
                
        topoChanger_[piston1LayerID].disable();
        topoChanger_[piston2LayerID].disable();
    }
    else if (simplePistonMeshMovement_ && (maxPistonPos <= pistoPositionThres_) && (deltaPos_ != 0.0) && (deltaZ1 > 0.0) && (deltaZ2 < 0.0) && (maxPistonPos > (pistoPositionThres_ - deltaPos_)))
    {
        // SimplePistonEngineMesh approach with delta for compression deformation
        Info << "simplePistonEngineMesh mode with delta for compression deformation" << endl;
        simplePistonEngineMesh = true;
        topoChanger_[piston1LayerID].disable();
        topoChanger_[piston2LayerID].disable();
    }
    else if (realDeformation)
    {
        // Disable layer addition
        Info << "Mesh deformation mode" << endl;
        topoChanger_[piston1LayerID].disable();
        topoChanger_[piston2LayerID].disable();
    }
    else 
    {
        // Enable layer addition
        Info << "Piston layering mode" << endl;
        topoChanger_[piston1LayerID].enable();
        topoChanger_[piston2LayerID].enable();
    }

    scalar minLayerThickness1 = piston1Layers.minLayerThickness();
    scalar minLayerThickness2 = piston2Layers.minLayerThickness();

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
        
        //setV0();
        //resetMotion();
    }

    label newCellSize = cells().size();

    /*bool refined = false;
    
    if(newCellSize > oldCellSize)
    {
        refined = true;
    }*/

    Info << "virtualPiston1Position [m] = " << virtualPiston1Position() << endl;
    Info << "virtualPiston2Position [m] = " << virtualPiston2Position() << endl;
    Info << "deckHeight [m] = " << deckHeight_ << endl;

    // Mesh in three parts:
    // - pistonPoints - move with deltaZ
    // - headPoints - do not move

    const pointZoneMesh& pZones = pointZones();
    label headPtsIndex = pZones.findZoneID("headPoints");
    label piston1PtsIndex = pZones.findZoneID("piston1Points");
    label piston2PtsIndex = pZones.findZoneID("piston2Points");
    const labelList& piston1Points = pZones[piston1PtsIndex];
    const labelList& piston2Points = pZones[piston2PtsIndex];
    const labelList& headPoints = pZones[headPtsIndex];

    // Whether point displacement is by scaling
    boolList scaleDisp(nPoints(), true);
    label nScaled = nPoints();
    List<bool> piston1Point(newPoints.size(), false);
    List<bool> piston2Point(newPoints.size(), false);
    List<bool> headPoint(newPoints.size(), false);
    List<bool> piston1BelowPoint(newPoints.size(), false);
    List<bool> piston2BelowPoint(newPoints.size(), false);

    forAll(piston1Points, i)
    {
        label pointI = piston1Points[i];
        piston1Point[pointI] = true;
        point& p = newPoints[pointI];

        if (p.z() < piston1Position() - 1.0e-6)
        {
            scaleDisp[pointI] = false;
            nScaled--;
        }
    }
    
    forAll(piston2Points, i)
    {
        label pointI = piston2Points[i];
        piston2Point[pointI] = true;
        point& p = newPoints[pointI];

        if (p.z() > piston2Position() + 1.0e-6)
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
        if(points()[i].z() < piston1Position() && !piston1Point[i])
        {
            scaleDisp[i] = false;
            piston1BelowPoint[i] = true;
        }
        
        if(points()[i].z() > piston2Position() && !piston2Point[i])
        {
            scaleDisp[i] = false;
            piston2BelowPoint[i] = true;
        }
    }

    if (simplePistonEngineMesh)
    {
        forAll (newPoints, pointi)
	{
	    point& p = newPoints[pointi];
	    scalar xDist = mag(p.x() - xCylCentreCoord_);
	    scalar yDist = mag(p.y() - yCylCentreCoord_);
	    scalar rCalc = sqrt(sqr(xDist) + sqr(yDist));
	    	  
	    if (rCalc <= radius_)	  
	    {
	        //- SimplePistonEngineMesh, work only on cylinder points    
	        if (!frozenTopMovement && !frozenBottomMovement && !frozenFullMovement)
	        {
	            if (p.z() < piston1Position())          // In piston1 bowl
	            {
	                p.z() += deltaZ1;
	            }
	            else if (p.z() < deckHeight_)           // In liner1 region
	            {
	                p.z() += 
		             deltaZ1
                           * (deckHeight_ - p.z())/(deckHeight_ - piston1Position());
	            }
	            else if (p.z() < piston2Position())     // In liner2 region
	            {
	                p.z() += 
		             deltaZ2
                           * (p.z() - deckHeight_)/(piston2Position() - deckHeight_);
	            }
	            else                                    // In piston2 bowl
	            {
	                p.z() += deltaZ2;
	            }
	        }    
	        //- FrozenTopMovement, work only on cylinder points    
	        else if (frozenTopMovement && !frozenBottomMovement && !frozenFullMovement)
	        {
	            if (p.z() < piston1Position())          // In piston1 bowl
	            {
	                p.z() += deltaZ1;
	            }
	            else if (p.z() < deckHeight_)           // In liner1 region
	            {
	                p.z() += 
		             deltaZ1
                           * (deckHeight_ - p.z())/(deckHeight_ - piston1Position());
	            }
	            else if (p.z() < (piston2Position() - frozenTopThres_))       // In liner2 region
	            {
	                p.z() += 
		             deltaZ2
                           * (p.z() - deckHeight_)/((piston2Position() - frozenTopThres_) - deckHeight_);
	            }
	            else                                    // In piston2 bowl
	            {
	                p.z() += deltaZ2;
	            }
	        }  
	        //- FrozenBottomMovement, work only on cylinder points  
	        else if (!frozenTopMovement && frozenBottomMovement && !frozenFullMovement)
	        {
	            if (p.z() < (piston1Position() + frozenBottomThres_))          // In piston1 bowl
	            {
	                p.z() += deltaZ1;
	            }
	            else if (p.z() < deckHeight_)            // In liner1 region
	            {
	                p.z() += 
		             deltaZ1
                           * (deckHeight_ - p.z())/(deckHeight_ - (piston1Position() + frozenBottomThres_));
	            }
	            else if (p.z() < piston2Position())      // In liner2 region
	            {
	                p.z() += 
		             deltaZ2
                           * (p.z() - deckHeight_)/(piston2Position() - deckHeight_);
	            }
	            else                                     // In piston2 bowl
	            {
	                p.z() += deltaZ2;
	            }
	        }    
	        //- FrozenFullMovement, work only on cylinder points
	        else if (frozenFullMovement)
	        {
	            if (p.z() < (piston1Position() + frozenBottomThres_))          // In piston1 bowl
	            {
	                p.z() += deltaZ1;
	            }
	            else if (p.z() < deckHeight_)            // In liner1 region
	            {
	                p.z() += 
		             deltaZ1
                           * (deckHeight_ - p.z())/(deckHeight_ - (piston1Position() + frozenBottomThres_));
	            }
	            else if (p.z() < (piston2Position() - frozenTopThres_))       // In liner2 region
	            {
	                p.z() += 
		             deltaZ2
                           * (p.z() - deckHeight_)/((piston2Position() - frozenTopThres_) - deckHeight_);
	            }
	            else                                    // In piston2 bowl
	            {
	                p.z() += deltaZ2;
	            }
	        }    
	    }               
        }
    }    
    else if (realDeformation && scalePoints_)
    {
        forAll(scaleDisp, pointI)
        {
            point& p = newPoints[pointI];

            if (scaleDisp[pointI] && (p.z() < deckHeight_))
            {
                p.z() +=
                    deltaZ1
                  * (deckHeight_ - p.z())/(deckHeight_ - piston1Position());
            }
            else if (scaleDisp[pointI] && (p.z() > deckHeight_))
            {
                p.z() +=
                    deltaZ2
                  * (p.z() - deckHeight_)/(piston2Position() - deckHeight_);
            }
            else
            {
                if (!headPoint[pointI] && !piston1BelowPoint[pointI] && !piston2BelowPoint[pointI] && (p.z() < piston1Position() - 1.0e-6))
                {
                    p.z() += deltaZ1;
                }
                else if (!headPoint[pointI] && !piston1BelowPoint[pointI] && !piston2BelowPoint[pointI] && (p.z() > piston2Position() + 1.0e-6))
                {
                    p.z() += deltaZ2;
                }
            }
        }

        // Mesh refinement

        forAll(points(), i)
        {
            if(!piston1Point[i] && !piston2Point[i] && movePointsBelowPiston_ && newPoints[i].z() < piston1Position())
            {
                point& p = newPoints[i];
                p.z() += deltaZ1;
            }
            else if(!piston1Point[i] && !piston2Point[i] && movePointsBelowPiston_ && newPoints[i].z() > piston2Position())
            {
                point& p = newPoints[i];
                p.z() += deltaZ2;
            }
        }
    }
    else
    {
        // Always move pistons
        scalar piston1TopZ = -GREAT;
        forAll(piston1Points, i)
        {
            point& p = newPoints[piston1Points[i]];
            p.z() += deltaZ1;
            piston1TopZ = max(piston1TopZ, p.z());
        }
        
        scalar piston2TopZ = -GREAT;
        forAll(piston2Points, i)
        {
            point& p = newPoints[piston2Points[i]];
            p.z() += deltaZ2;
            piston2TopZ = max(piston2TopZ, p.z());
        }
        
        // Mesh refinement
        forAll(points(), i)
        {
            if(!piston1Point[i] && !piston2Point[i] && movePointsBelowPiston_ && newPoints[i].z() < piston1Position())
            {
                point& p = newPoints[i];
                p.z() += deltaZ1;
                piston1BelowPoint[i] = true;
            }
            else if(!piston1Point[i] && !piston2Point[i] && movePointsBelowPiston_ && newPoints[i].z() > piston2Position())
            {
                point& p = newPoints[i];
                p.z() += deltaZ2;
                piston2BelowPoint[i] = true;
            }
        }

        // NN! fix. only needed for compression
        if (deltaZ1 > 0.0 && scalePoints_)
        {
            // check if piston1-points have moved beyond the layer above
            forAll(newPoints, i)
            {
                if (!piston1Point[i] && !piston1BelowPoint[i] && !piston2Point[i] && !piston2BelowPoint[i])
                {
                    if (virtualPiston1Position() > newPoints[i].z())
                    {
                        newPoints[i].z() = piston1TopZ + 0.9*minLayerThickness1;
                    }
                }
            }

        }
        
        if (deltaZ2 < 0.0 && scalePoints_)
        {
            // check if piston2-points have moved beyond the layer above
            forAll(newPoints, i)
            {
                if (!piston1Point[i] && !piston1BelowPoint[i] && !piston2Point[i] && !piston2BelowPoint[i])
                {
                    if (virtualPiston2Position() < newPoints[i].z())
                    {
                        newPoints[i].z() = piston2TopZ - 0.9*minLayerThickness2;
                    }
                }
            }

        }
    }

    if(localMorphing) 
    {
        const labelList& faceMap = topoChangeMap().faceMap();
        const labelList& reversePointMap = topoChangeMap().reversePointMap();
        const labelList& reverseFaceMap = topoChangeMap().reverseFaceMap();

        /*if(this->foundObject<surfaceScalarField>("phi"))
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
        }*/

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
        if (!simplePistonEngineMesh)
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

                if (moving())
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

                bool absolutePhi = false;
                
                if (moving())
                {
                    phi += fvc::interpolate(rho)*fvc::meshPhi(rho, U);
                    absolutePhi = true;
                }

                movePoints(newPoints);

                if (absolutePhi)
                {
                    phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
                }
            }
            else
            {
                movePoints(newPoints);
            }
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

    piston1Position() += deltaZ1;
    scalar piston1Speed = deltaZ1/engTime().deltaT().value();
    
    piston2Position() += deltaZ2;
    scalar piston2Speed = deltaZ2/engTime().deltaT().value();

    Info<< "clearance for piston 1: " << deckHeight_ - piston1Position() << nl
        << "Piston 1 speed = " << piston1Speed << " m/s" << endl;
        
    Info<< "clearance for piston 2: " << piston2Position() - deckHeight_ << nl
        << "Piston 2 speed = " << piston2Speed << " m/s" << endl;    

    Info << "Total cylinder volume at CA " << engTime().timeName() << " = " <<
    sum(V()) <<
    endl;

    return localMorphing;

}

// ************************************************************************* //
