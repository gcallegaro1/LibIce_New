/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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

/*---------------------------------------------------------------------------*\
                 |
    ------       |   Lib-ICE
  =========      |   Libraries and solvers for IC engine modeling
 |   o    |      |   using the OpenFOAM technology.
     \\          |   Developed by the Internal Combustion Engine Group
                 |   Department of Energy
  Lib-ICE        |   Politecnico di Milano
                 |
\*---------------------------------------------------------------------------*/

#include "fvMotionZonesEngineMesh.H"
#include "mapPolyMesh.H"
#include "polyTopoChange.H"
#include "addToRunTimeSelectionTable.H"
#include "GeometricField.H"
#include "volMesh.H"
#include "engineTime.H"
#include "pointField.H"
#include "fvPatchField.H"
#include "Switch.H"
#include "symmetryFvPatch.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fvMotionZonesEngineMesh, 0);
    addToRunTimeSelectionTable(engineTopoChangerMesh, fvMotionZonesEngineMesh, IOobject);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //




bool Foam::fvMotionZonesEngineMesh::realDeformation() const
{

    if (virtualPistonPosition() + engTime().pistonDisplacement().value() > deckHeight_ - SMALL)
    {
        return true;
    }
    else
    {
        return deformation();
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::fvMotionZonesEngineMesh::fvMotionZonesEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    piston_(*this, engTime().engineDict().subDict("piston")),
    valves_(*this, engTime().engineDict().lookup("fvMotionZonesEngineMesh")),
    pistonPosition_(-GREAT),
    virtualPistonPosition_(-GREAT),
    deckHeight_(GREAT),
    dynamicMeshDict_
    (
        IOobject
        (
            "dynamicMeshDict",
            engTime().constant(),
            *this,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    motionSolver_(*this, dynamicMeshDict_), //engTime().engineDict()),
    cylinderHeadName_(engTime().engineDict().lookup("cylinderHeadName")),
    linerName_(engTime().engineDict().lookup("linerName")),
    headCellSetName_(engTime().engineDict().lookup("headCellSetName")),
    constrainCylinderDeformation_(false),
    deltaHead_(-GREAT)
{

    if(engTime().engineDict().found("constrainCylinderDeformation"))
    {
        constrainCylinderDeformation_ = Switch(engTime().engineDict().lookup("constrainCylinderDeformation"));
        deltaHead_ = readScalar(engTime().engineDict().lookup("deltaHead"));
    }

    // Add zones and modifiers if not already there.
    addMeshZones();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::fvMotionZonesEngineMesh::setBoundaryVelocity(volVectorField& U)
{

    volVectorField::Boundary& bU = U.boundaryFieldRef();
    
    // Set valve velociaty
    forAll (valves(), valveI)
    {
        vector valveVel =
            valves()[valveI].curVelocity()*valves()[valveI].cs().R().e3();


        // If valve is present in geometry, set the motion
        if (valves()[valveI].stemPatchID().active())
        {
            // Bottom of the valve moves with given velocity
            bU[valves()[valveI].stemPatchID().index()] ==
                valveVel;
        }


    }

}




// ************************************************************************* //
