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

#include "wankelRotor.H"
#include "engineTime.H"
#include "polyMesh.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::wankelRotor::wankelRotor
(
    const polyMesh& mesh,
    const word& rotorPatchName,
    const word& statorPatchName,
    const autoPtr<coordinateSystem>& shaftCS
)
:
    mesh_(mesh),
    engineDB_(refCast<const rotaryWankel>(mesh.time())),
    rotorPatchID_(rotorPatchName, mesh.boundaryMesh()),
    statorPatchID_(statorPatchName, mesh.boundaryMesh()),
    csPtr_(shaftCS)   
{}


// Construct from dictionary
Foam::wankelRotor::wankelRotor
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    engineDB_(refCast<const rotaryWankel>(mesh.time())),
    rotorPatchID_(dict.lookup("rotorPatch"), mesh.boundaryMesh()),
    statorPatchID_(dict.lookup("statorPatch"), mesh.boundaryMesh()),
    csPtr_
    (
        coordinateSystem::New
        (
            mesh_,
            dict
        )
    )
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::wankelRotor::writeDict(Ostream& os) const
{
    os  << nl << token::BEGIN_BLOCK
        << "rotorPatch " << rotorPatchID_.name() << token::END_STATEMENT << nl
        << "statorPatch " << statorPatchID_.name() << token::END_STATEMENT << nl
        << token::END_BLOCK << endl;
}


// ************************************************************************* //
