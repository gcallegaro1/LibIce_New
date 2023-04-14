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

#include "fvMotionTwoStrokeEngineMesh.H"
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
    defineTypeNameAndDebug(fvMotionTwoStrokeEngineMesh, 0);
    addToRunTimeSelectionTable(engineTopoChangerMesh, fvMotionTwoStrokeEngineMesh, IOobject);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //




bool Foam::fvMotionTwoStrokeEngineMesh::realDeformation() const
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
Foam::fvMotionTwoStrokeEngineMesh::fvMotionTwoStrokeEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    piston_(*this, engTime().engineDict().subDict("piston")),
    valves_(*this, engTime().engineDict().lookup("fvMotionTwoStrokeEngineMesh")),
    pistonPosition_(-GREAT),
    virtualPistonPosition_(-GREAT),
    deckHeight_(GREAT),
//    motionSolver_(*this, engTime().engineDict().lookup("motionSolver")),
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
    cylinderPointSetName_(engTime().engineDict().lookup("cylinderPointSetName")),
    constrainCylinderDeformation_(false),
    deltaHead_(-GREAT),
    moveLiner_(false),
    pistonOffset_(0.0),
    linerOffset_(0.0),
    valveBottomOffset_(0.0),
    clearance_(engTime().engineDict().lookup("clearance")),
    movingPistonPatches_(0),
    fixedPatches_(0),
    fixedPointsName_(engTime().engineDict().lookup("fixedPointsName")),
    fixLinerPoints_(engTime().engineDict().lookupOrDefault("fixLinerPoints", false)),
    bore_(engTime().engineDict().lookup("bore"))
{

    if(engTime().engineDict().found("pistonOffset"))
    {
        pistonOffset_ = (readScalar(engTime().engineDict().lookup("pistonOffset")));
    }

    if(engTime().engineDict().found("linerOffset"))
    {
        linerOffset_ = (readScalar(engTime().engineDict().lookup("linerOffset")));
    }

    if(engTime().engineDict().found("valveBottomOffset"))
    {
        valveBottomOffset_ = (readScalar(engTime().engineDict().lookup("valveBottomOffset")));
    }

    if(engTime().engineDict().found("constrainCylinderDeformation"))
    {
        constrainCylinderDeformation_ = Switch(engTime().engineDict().lookup("constrainCylinderDeformation"));
        deltaHead_ = readScalar(engTime().engineDict().lookup("deltaHead"));
    }

    if(engTime().engineDict().found("moveLiner"))
    {
        moveLiner_ = Switch(engTime().engineDict().lookup("moveLiner"));

    }



    if(engTime().engineDict().found("movingPistonPatches"))
    {
        movingPistonPatches_ = wordList(engTime().engineDict().lookup("movingPistonPatches"));

    }

    if(engTime().engineDict().found("fixedPatches"))
    {
        fixedPatches_ = wordList(engTime().engineDict().lookup("fixedPatches"));
    }

    // Add zones and modifiers if not already there.
    addMeshZones();
    setVirtualPositions();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::fvMotionTwoStrokeEngineMesh::setBoundaryVelocity(volVectorField& U)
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


    if(pistonOffset_ > 0.0)
    {
        scalar linerIndex = boundaryMesh().findPatchID("liner");

        vector pistonVel =
                piston().cs().R().e3()*engineTime_.pistonSpeed().value();



        forAll(boundary()[linerIndex], facei)
        {
            if(boundary()[linerIndex].Cf()[facei].z() < (pistonPosition() + pistonOffset_))
            {
                bU[linerIndex][facei] = pistonVel;
            }
        }
    }

}

Foam::scalarField Foam::fvMotionTwoStrokeEngineMesh::maxValvesLift()
{
    scalarField maxLift(valves_.size());
    forAll(maxLift, mi)
    {
        maxLift[mi] = valves_[mi].maxLift();
    }
    return maxLift;
}

Foam::scalarField Foam::fvMotionTwoStrokeEngineMesh::curValvesLift()
{
    scalarField curLift(valves_.size());
    forAll(curLift, mi)
    {
        curLift[mi] = valves_[mi].curLift();
    }
    return curLift;
}



// ************************************************************************* //
