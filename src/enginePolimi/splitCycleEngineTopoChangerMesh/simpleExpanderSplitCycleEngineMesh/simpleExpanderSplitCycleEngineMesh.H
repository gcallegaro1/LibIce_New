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

Class
    Foam::simpleExpanderSplitCycleEngineMesh

Description
    Foam::simpleExpanderSplitCycleEngineMesh

SourceFiles
    simpleExpanderSplitCycleEngineMesh.C

\*---------------------------------------------------------------------------*/

#ifndef simpleExpanderSplitCycleEngineMesh_H
#define simpleExpanderSplitCycleEngineMesh_H

#include "splitCycleEngineTopoChangerMesh.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class simpleExpanderSplitCycleEngineMesh Declaration
\*---------------------------------------------------------------------------*/

class simpleExpanderSplitCycleEngineMesh
:
    public splitCycleEngineTopoChangerMesh
{
    // Private data

        label pistonIndex_;
        label linerIndex_;
        label cylinderHeadIndex_;

        dimensionedScalar deckHeight_;
        dimensionedScalar pistonPosition_;

        dimensionedScalar pistonLayers_;


        word pistonPointSetName_;

        word pistonCellSetName_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        simpleExpanderSplitCycleEngineMesh(const simpleExpanderSplitCycleEngineMesh&);

        //- Disallow default bitwise assignment
        void operator=(const simpleExpanderSplitCycleEngineMesh&);

        //- Add zones for mesh motion
        void addMeshZones();

public:

    //- Runtime type information
    TypeName("simpleExpanderSplitCycle");


    // Constructors

        //- Construct from IOobject

        explicit simpleExpanderSplitCycleEngineMesh(const IOobject& io, bool addZonesAndModifiers);

    // Destructor

        ~simpleExpanderSplitCycleEngineMesh();


    // Member Functions

        // Edit

            virtual bool update();
            void setBoundaryVelocity(volVectorField& U){};
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
