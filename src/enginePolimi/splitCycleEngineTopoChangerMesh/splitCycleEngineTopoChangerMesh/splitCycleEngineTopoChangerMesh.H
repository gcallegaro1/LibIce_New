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

Class
    splitCycleEngineTopoChangerMesh

Description
    Base class for engine mesh with topological changes

SourceFiles
    splitCycleEngineTopoChangerMesh.C
    newTopoFvMesh.C

\*---------------------------------------------------------------------------*/

#ifndef splitCycleEngineTopoChangerMesh_H
#define splitCycleEngineTopoChangerMesh_H

#include "fvMesh.H"
#include "polyTopoChanger.H"
#include "engineTime.H"
#include "splitCycle.H"
#include "volPointInterpolation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class splitCycleEngineTopoChangerMesh Declaration
\*---------------------------------------------------------------------------*/

class splitCycleEngineTopoChangerMesh
:
    public fvMesh
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        splitCycleEngineTopoChangerMesh(const splitCycleEngineTopoChangerMesh&);

        //- Disallow default bitwise assignment
        void operator=(const splitCycleEngineTopoChangerMesh&);


protected:

    // Protected Data

        polyTopoChanger topoChanger_;

        //- Engine database
        const splitCycle& engineTime_;


public:

    //- Runtime type information
    TypeName("splitCycleEngineTopoChangerMesh");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            splitCycleEngineTopoChangerMesh,
            IOobject,
            (
                const IOobject& io,
                bool addZonesAndModifiers
            ),
            (io, addZonesAndModifiers)
        );


    // Constructors

        //- Construct from objectRegistry, and read/write options
        explicit splitCycleEngineTopoChangerMesh
        (
            const IOobject& io,
            bool addZonesAndModifiers = true
        );


    // Selectors

        //- Select null constructed
        static autoPtr<splitCycleEngineTopoChangerMesh> New
        (
            const IOobject& io,
            bool addZonesAndModifiers = true
        );

    // Destructor

        virtual ~splitCycleEngineTopoChangerMesh();


    // Member Functions

        //- Update the mesh for both mesh motion and topology change
        virtual bool update() = 0;

        //- Update the mesh for both mesh motion and topology change
        virtual void moveRegion(fvMesh& regionMesh){}


    // Access

        const splitCycle& engTime() const
        {
            return engineTime_;
        }


    // Member Functions

        //- Set Boundary Velocities
        virtual void setBoundaryVelocity(volVectorField& U) = 0;

        virtual scalarField maxValvesLift()
        {
            return scalarField(0);
        }

        virtual scalarField curValvesLift()
        {
            return scalarField(0);
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
