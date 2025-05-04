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

#include "simpleTwoStrokeEngineMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcMeshPhi.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(simpleTwoStrokeEngineMesh, 0);

addToRunTimeSelectionTable(engineTopoChangerMesh, simpleTwoStrokeEngineMesh, IOobject);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

simpleTwoStrokeEngineMesh::simpleTwoStrokeEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    pistonIndex_(-1),
    linerIndex_(-1),
    cylinderHeadIndex_(-1),
    deckHeight_("deckHeight", dimLength, GREAT),
    pistonPosition_("pistonPosition", dimLength, -GREAT),
    pistonLayers_("pistonLayers", dimLength, 0.0),

    cylinderHeadName_(engTime().engineDict().lookup("cylinderHeadName")),
    linerName_(engTime().engineDict().lookup("linerName")),
    pistonName_(engTime().engineDict().lookup("pistonName")),

    cylinderPointZoneName_(engTime().engineDict().lookup("cylinderPointZoneName")),
    rotaryValvePointZoneName_(engTime().engineDict().lookup("rotaryValvePointZoneName")),

    rotaryValveAxis_(vector::zero),
    rotaryValveCenter_(vector::zero),

    activateRotaryValve_(engTime().engineDict().lookupOrDefault("activateRotaryValve", false))

{

    if(engTime().engineDict().found("rotaryValveAxis"))
    {
        rotaryValveAxis_ = engTime().engineDict().lookup("rotaryValveAxis");
    }

    if(engTime().engineDict().found("rotaryValveCenter"))
    {
        rotaryValveCenter_ = engTime().engineDict().lookup("rotaryValveCenter");
    }

    checkAndCalculate();
}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

simpleTwoStrokeEngineMesh::~simpleTwoStrokeEngineMesh()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool simpleTwoStrokeEngineMesh::update()
{
    scalar deltaZ = engTime().pistonDisplacement().value();
    Info<< "deltaZ = " << deltaZ << endl;

    // Position of the top of the static mesh layers above the piston
    scalar pistonPlusLayers = pistonPosition_.value() + pistonLayers_.value();

    label cylinderPointIndex = pointZones().findZoneID(cylinderPointZoneName_);

    if(cylinderPointIndex < 0)
    {
       FatalErrorIn("point zone called") << cylinderPointZoneName_ << " not found in the mesh" << endl;
    }

    const pointZone& cylinderPoints = pointZones()[cylinderPointIndex];

    pointField newPoints = points();

    forAll(cylinderPoints, cpi)
    {
        point& p = newPoints[cylinderPoints[cpi]];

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


    if(activateRotaryValve_)
    {

        label rotaryValvePointIndex = pointZones().findZoneID(rotaryValvePointZoneName_);

        if(rotaryValvePointIndex < 0)
        {
           FatalErrorIn("point zone called") << rotaryValvePointZoneName_ << " not found in the mesh" << endl;
        }

        const pointZone& rvPoints = pointZones()[rotaryValvePointIndex];

        forAll(rvPoints, rvi)
        {
            point& p = newPoints[rvPoints[rvi]];

            scalar dx = p.x() - rotaryValveCenter_.x();
            scalar dy = p.y() - rotaryValveCenter_.y();
            scalar dz = p.z() - rotaryValveCenter_.z();

            scalar cx = (1.0 - rotaryValveAxis_.x());
            scalar cy = (1.0 - rotaryValveAxis_.y());
            scalar cz = (1.0 - rotaryValveAxis_.z());

            //scalar dist = sqrt(cx*pow(dx,2.0)+cy*pow(dy,2.0)+cz*pow(dz,2.0));

            vector omega = rotaryValveAxis_ * engTime().rpm().value() * 2.0 * constant::mathematical::pi / 60.0;
            vector dist(cx * dx , cy * dy , cz * dz);

            vector displ = (omega ^ dist) * engTime().deltaTValue();

            p += displ;

        }


    }

    movePoints(newPoints);
    pistonPosition_.value() += deltaZ;
    scalar pistonSpeed = deltaZ/engTime().deltaT().value();

    Info<< "clearance: " << deckHeight_.value() - pistonPosition_.value() << nl
        << "Piston speed = " << pistonSpeed << " m/s" << endl;

    return false;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
