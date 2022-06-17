/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2009 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "simpleSplitCycleEngineMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcMeshPhi.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(simpleSplitCycleEngineMesh, 0);

addToRunTimeSelectionTable(splitCycleEngineTopoChangerMesh, simpleSplitCycleEngineMesh, IOobject);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

simpleSplitCycleEngineMesh::simpleSplitCycleEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:

    splitCycleEngineTopoChangerMesh(io),

    pistonIndex_(-1),
    linerIndex_(-1),
    cylinderHeadIndex_(-1),
    deckHeight_("deckHeight", dimLength, GREAT),
    pistonPosition_("pistonPosition", dimLength, -GREAT),
    pistonLayers_("pistonLayers", dimLength, 0.0),

    pistonCIndex_(-1),
    linerCIndex_(-1),
    cylinderHeadCIndex_(-1),
    deckHeightC_("deckHeightC", dimLength, GREAT),
    pistonPositionC_("pistonPositionC", dimLength, -GREAT),
    pistonLayersC_("pistonLayersC", dimLength, 0.0),

    pistonPointSetName_(engTime().engineDict().lookup("pistonPointSetName")),
    pistonCPointSetName_(engTime().engineDict().lookup("pistonCPointSetName")),

    pistonCellSetName_(engTime().engineDict().lookup("pistonCellSetName")),
    pistonCCellSetName_(engTime().engineDict().lookup("pistonCCellSetName"))

{

    bool foundPiston = false;
    bool foundLiner = false;
    bool foundCylinderHead = false;

    forAll(boundary(), i)
    {
        if (boundary()[i].name() == "piston")
        {
            pistonIndex_ = i;
            foundPiston = true;
        }
        else if (boundary()[i].name() == "liner")
        {
            linerIndex_ = i;
            foundLiner = true;
        }
        else if (boundary()[i].name() == "cylinderHead")
        {
            cylinderHeadIndex_ = i;
            foundCylinderHead = true;
        }
    }

    reduce(foundPiston, orOp<bool>());
    reduce(foundLiner, orOp<bool>());
    reduce(foundCylinderHead, orOp<bool>());

    if (!foundPiston)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find piston patch"
            << exit(FatalError);
    }

    if (!foundLiner)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find liner patch"
            << exit(FatalError);
    }

    if (!foundCylinderHead)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find cylinderHead patch"
            << exit(FatalError);
    }

    {
        if (pistonIndex_ != -1)
        {
            pistonPosition_.value() = -GREAT;
            if (boundary()[pistonIndex_].patch().localPoints().size())
            {
                pistonPosition_.value() =
                    max(boundary()[pistonIndex_].patch().localPoints()).z();
            }
        }
        reduce(pistonPosition_.value(), maxOp<scalar>());

        if (cylinderHeadIndex_ != -1)
        {
            deckHeight_.value() = GREAT;
            if (boundary()[cylinderHeadIndex_].patch().localPoints().size())
            {
                deckHeight_.value() = min
                (
                    boundary()[cylinderHeadIndex_].patch().localPoints()
                ).z();
            }
        }
        reduce(deckHeight_.value(), minOp<scalar>());

        Info<< "deckHeight: " << deckHeight_.value() << nl
            << "piston position: " << pistonPosition_.value() << endl;
    }


    if (engTime().engineDict().found("pistonLayers"))
    {
        engTime().engineDict().lookup("pistonLayers") >> pistonLayers_;
    }

//***********//

    bool foundPistonC = false;
    bool foundLinerC = false;
    bool foundCylinderHeadC = false;

    forAll(boundary(), i)
    {
        if (boundary()[i].name() == "pistonC")
        {
            pistonCIndex_ = i;
            foundPistonC = true;
        }
        else if (boundary()[i].name() == "linerC")
        {
            linerCIndex_ = i;
            foundLinerC = true;
        }
        else if (boundary()[i].name() == "cylinderHeadC")
        {
            cylinderHeadCIndex_ = i;
            foundCylinderHeadC = true;
        }
    }

    reduce(foundPistonC, orOp<bool>());
    reduce(foundLinerC, orOp<bool>());
    reduce(foundCylinderHeadC, orOp<bool>());

    if (!foundPistonC)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find pistonC patch"
            << exit(FatalError);
    }

    if (!foundLinerC)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find linerC patch"
            << exit(FatalError);
    }

    if (!foundCylinderHeadC)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find cylinderHeadC patch"
            << exit(FatalError);
    }

    {
        if (pistonCIndex_ != -1)
        {
            pistonPositionC_.value() = -GREAT;
            if (boundary()[pistonCIndex_].patch().localPoints().size())
            {
                pistonPositionC_.value() =
                    max(boundary()[pistonCIndex_].patch().localPoints()).z();
            }
        }
        reduce(pistonPositionC_.value(), maxOp<scalar>());

        if (cylinderHeadCIndex_ != -1)
        {
            deckHeightC_.value() = GREAT;
            if (boundary()[cylinderHeadCIndex_].patch().localPoints().size())
            {
                deckHeightC_.value() = min
                (
                    boundary()[cylinderHeadCIndex_].patch().localPoints()
                ).z();
            }
        }
        reduce(deckHeightC_.value(), minOp<scalar>());

        Info<< "deckHeightC: " << deckHeightC_.value() << nl
            << "pistonC position: " << pistonPositionC_.value() << endl;
    }

    if (engTime().engineDict().found("pistonLayersC"))
    {
        engTime().engineDict().lookup("pistonLayersC") >> pistonLayersC_;
    }

//***********//

    addMeshZones();

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

simpleSplitCycleEngineMesh::~simpleSplitCycleEngineMesh()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool simpleSplitCycleEngineMesh::update()
{

    pointField newPoints = points();

    scalar deltaZ = engTime().pistonDisplacement().value();
    Info<< "deltaZ = " << deltaZ << endl;

    // Position of the top of the static mesh layers above the piston
    scalar pistonPlusLayers = pistonPosition_.value() + pistonLayers_.value();

    label pistonPointsZoneIndex = pointZones().findZoneID("pistonPoints");

    if(pistonPointsZoneIndex > -1)
    {

        const pointZone& pistonPts = pointZones()[pistonPointsZoneIndex];

        forAll (pistonPts, pti)
        {

            label pointi = pistonPts[pti];

            point& p = newPoints[pointi];

            if (p.z() < pistonPlusLayers)           // In piston bowl
            {
                p.z() += deltaZ;
            }
            else if (p.z() < deckHeight_.value())   // In liner region
            {
                p.z() +=
                    deltaZ
                   *(deckHeight_.value() - p.z())
                   /(deckHeight_.value() - pistonPlusLayers);
            }
        }

    }

    scalar deltaZC = engTime().pistonDisplacementC().value();
    Info<< "deltaZ = " << deltaZC << endl;

    // Position of the top of the static mesh layers above the piston
    scalar pistonPlusLayersC = pistonPositionC_.value() + pistonLayersC_.value();

    label pistonCPointsZoneIndex = pointZones().findZoneID("pistonPointsC");

    if(pistonCPointsZoneIndex > -1)
    {

        const pointZone& pistonCPts = pointZones()[pistonCPointsZoneIndex];

        forAll (pistonCPts, pti)
        {

            label pointi = pistonCPts[pti];

            point& p = newPoints[pointi];

            if (p.z() < pistonPlusLayersC)           // In piston bowl
            {
                p.z() += deltaZC;
            }
            else if (p.z() < deckHeightC_.value())   // In liner region
            {
                p.z() +=
                    deltaZC
                   *(deckHeightC_.value() - p.z())
                   /(deckHeightC_.value() - pistonPlusLayersC);
            }
        }

    }

    movePoints(newPoints);

    pistonPosition_.value() += deltaZ;
    pistonPositionC_.value() += deltaZC;
    scalar pistonSpeed = deltaZ/engTime().deltaT().value();

    Info<< "clearance: " << deckHeight_.value() - pistonPosition_.value() << nl
        << "Piston speed = " << pistonSpeed << " m/s" << endl;

    return false;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
