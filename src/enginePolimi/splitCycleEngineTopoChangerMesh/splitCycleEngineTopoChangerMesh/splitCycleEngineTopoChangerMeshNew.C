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

#include "splitCycleEngineTopoChangerMesh.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::splitCycleEngineTopoChangerMesh> Foam::splitCycleEngineTopoChangerMesh::New
(
    const Foam::IOobject& io,
	bool addZonesAndModifiers
)
{
    word splitCycleEngineTopoChangerMeshTypeName;

    // Enclose the creation of the engineGeometry to ensure it is
    // deleted before the splitCycleEngineTopoChangerMesh is created otherwise the dictionary
    // is entered in the database twice
    {
        IOdictionary engineGeometryDict
        (
            IOobject
            (
                "engineGeometry",
                io.time().constant(),
                io.db(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        engineGeometryDict.lookup("splitCycleEngineTopoChangerMesh") >> splitCycleEngineTopoChangerMeshTypeName;
    }

    Info<< "Selecting splitCycleEngineTopoChangerMesh " << splitCycleEngineTopoChangerMeshTypeName << endl;

    IOobjectConstructorTable::iterator cstrIter =
        IOobjectConstructorTablePtr_->find(splitCycleEngineTopoChangerMeshTypeName);

    if (cstrIter == IOobjectConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "splitCycleEngineTopoChangerMesh::New(const IOobject&)"
        )   << "Unknown splitCycleEngineTopoChangerMesh type " << splitCycleEngineTopoChangerMeshTypeName
            << endl << endl
            << "Valid splitCycleEngineTopoChangerMesh types are :" << endl
            << IOobjectConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    return autoPtr<splitCycleEngineTopoChangerMesh>(cstrIter()(io, addZonesAndModifiers));
}


// ************************************************************************* //
