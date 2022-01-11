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

#include "simpleOpposedEnginePiston.H"
#include "engineTime.H"
#include "polyMesh.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
Foam::simpleOpposedEnginePiston::simpleOpposedEnginePiston
(
    const polyMesh& mesh,
    const word& piston1PatchName,
    const word& piston2PatchName,
    const autoPtr<coordinateSystem>& piston1CS,
    const autoPtr<coordinateSystem>& piston2CS,
    const scalar minLayer,
    const scalar maxLayer,
    const scalar minMaxLayer,
    const scalar maxMaxLayer
)
:
    mesh_(mesh),
    engineDB_(refCast<const engineTime>(mesh.time())),
    patch1ID_(piston1PatchName, mesh.boundaryMesh()),
    patch2ID_(piston2PatchName, mesh.boundaryMesh()),
    csPtr1_(piston1CS),
    csPtr2_(piston2CS),
    minLayer_(minLayer),
    maxLayer_(maxLayer),
    minMaxLayer_(minMaxLayer),
    maxMaxLayer_(maxMaxLayer)   
{}


// Construct from dictionary
Foam::simpleOpposedEnginePiston::simpleOpposedEnginePiston
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    engineDB_(refCast<const engineTime>(mesh_.time())),
    patch1ID_(dict.lookup("patch1"), mesh.boundaryMesh()),
    patch2ID_(dict.lookup("patch2"), mesh.boundaryMesh()),
    csPtr1_
    (
        coordinateSystem::New
        (
            mesh_,
            dict
        )
    ),
    csPtr2_
    (
        coordinateSystem::New
        (
            mesh_,
            dict
        )
    ),
    minLayer_(readScalar(dict.lookup("minLayer"))),
    maxLayer_(readScalar(dict.lookup("maxLayer"))),
    minMaxLayer_(0),
    maxMaxLayer_(0)   
{
    if(dict.found("minMaxLayer"))
    {
        minMaxLayer_ = (readScalar(dict.lookup("minMaxLayer")));
    }
    if(dict.found("maxMaxLayer"))
    {
        maxMaxLayer_ = (readScalar(dict.lookup("maxMaxLayer")));
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::simpleOpposedEnginePiston::writeDict(Ostream& os) const
{
    os  << nl << token::BEGIN_BLOCK
        << "patch 1 " << patch1ID_.name() << token::END_STATEMENT << nl
        << "patch 2 " << patch2ID_.name() << token::END_STATEMENT << nl
        << "minLayer " << minLayer_ << token::END_STATEMENT << nl
        << "maxLayer " << maxLayer_ << token::END_STATEMENT << nl
        << token::END_BLOCK << endl;
}


// ************************************************************************* //
