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

#include "opposedEnginePiston.H"
#include "engineTime.H"
#include "polyMesh.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::opposedEnginePiston::opposedEnginePiston
(
    const polyMesh& mesh,
    const word& piston1PatchName,
    const word& piston2PatchName,
    const autoPtr<coordinateSystem>& piston1CS,
    const autoPtr<coordinateSystem>& piston2CS,
    const scalar minLayer,
    const scalar maxLayer,
    const word& piston1PointSetName,
    const word& piston1FaceSetName,
    const word& piston1CellSetName,
    const word& bowlInPiston1PatchName,
    const word& piston2PointSetName,
    const word& piston2FaceSetName,
    const word& piston2CellSetName,
    const word& bowlInPiston2PatchName,
    const word& bowlInCylinderPatchName
)
:
    simpleOpposedEnginePiston
    (
        mesh,
        piston1PatchName,
        piston2PatchName,
        piston1CS,
        piston2CS,
        minLayer,
        maxLayer
    ),
    piston1PointSetName_(piston1PointSetName),
    piston1FaceSetName_(piston1FaceSetName),
    piston1CellSetName_(piston1PointSetName),
    bowlInPiston1PatchID_(bowlInPiston1PatchName, mesh.boundaryMesh()),
    piston2PointSetName_(piston2PointSetName),
    piston2FaceSetName_(piston2FaceSetName),
    piston2CellSetName_(piston2PointSetName),
    bowlInPiston2PatchID_(bowlInPiston2PatchName, mesh.boundaryMesh()),
    bowlInCylinderPatchID_(bowlInCylinderPatchName, mesh.boundaryMesh())
{}


// Construct from dictionary
Foam::opposedEnginePiston::opposedEnginePiston
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    simpleOpposedEnginePiston(mesh, dict),
    piston1PointSetName_(dict.lookup("piston1PointSetName")),
    piston1FaceSetName_(dict.lookup("piston1FaceSetName")),
    piston1CellSetName_(dict.lookup("piston1CellSetName")),
    bowlInPiston1PatchID_
    (
        dict.lookup("bowlInPiston1PatchName"),
        mesh.boundaryMesh()
    ),
    piston2PointSetName_(dict.lookup("piston2PointSetName")),
    piston2FaceSetName_(dict.lookup("piston2FaceSetName")),
    piston2CellSetName_(dict.lookup("piston2CellSetName")),
    bowlInPiston2PatchID_
    (
        dict.lookup("bowlInPiston2PatchName"),
        mesh.boundaryMesh()
    ),
    bowlInCylinderPatchID_
    (
        dict.lookup("bowlInCylinderPatchName"),
        mesh.boundaryMesh()
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::opposedEnginePiston::writeDict(Ostream& os) const
{
    simpleOpposedEnginePiston::writeDict(os);
    os  << nl << token::BEGIN_BLOCK
        << "piston1PointSetName " << piston1PointSetName_
        << token::END_STATEMENT << nl
        << "piston1FaceSetName " << piston1FaceSetName_
        << token::END_STATEMENT << nl
        << "piston1CellSetName " << piston1CellSetName_
        << token::END_STATEMENT << nl
        << "piston2PointSetName " << piston2PointSetName_
        << token::END_STATEMENT << nl
        << "piston2FaceSetName " << piston2FaceSetName_
        << token::END_STATEMENT << nl
        << "piston2CellSetName " << piston2CellSetName_
        << token::END_STATEMENT << nl
        << token::END_BLOCK << endl;
}


// ************************************************************************* //
