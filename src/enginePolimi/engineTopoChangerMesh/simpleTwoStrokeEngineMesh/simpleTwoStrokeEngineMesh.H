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
    Foam::simpleTwoStrokeEngineMesh

Description
    Foam::simpleTwoStrokeEngineMesh

SourceFiles
    simpleTwoStrokeEngineMesh.C

\*---------------------------------------------------------------------------*/

#ifndef simpleTwoStrokeEngineMesh_H
#define simpleTwoStrokeEngineMesh_H

#include "engineTopoChangerMesh.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class simpleTwoStrokeEngineMesh Declaration
\*---------------------------------------------------------------------------*/

class simpleTwoStrokeEngineMesh
:
    public engineTopoChangerMesh
{
    // Private data

        label pistonIndex_;
        label linerIndex_;
        label cylinderHeadIndex_;

        dimensionedScalar deckHeight_;
        dimensionedScalar pistonPosition_;

        dimensionedScalar pistonLayers_;

        //- Cylinder head name
        word cylinderHeadName_;

        //- Cylinder head name
        word linerName_;

        //- Cylinder head name
        word pistonName_;

        //- Cylinder point zone
        word cylinderPointZoneName_;

        //- Rotary valve point zone
        word rotaryValvePointZoneName_;

        vector rotaryValveAxis_;
        vector rotaryValveCenter_;

        Switch activateRotaryValve_;


    // Private Member Functions

        //- Check if all patches exist, then calculate virtualPistonPosition,
        //- pistonPosition and deckHeight for the first time
        void checkAndCalculate();

        //- Disallow default bitwise copy construct
        simpleTwoStrokeEngineMesh(const simpleTwoStrokeEngineMesh&);

        //- Disallow default bitwise assignment
        void operator=(const simpleTwoStrokeEngineMesh&);


public:

    //- Runtime type information
    TypeName("simpleTwoStroke");


    // Constructors

        //- Construct from IOobject

        explicit simpleTwoStrokeEngineMesh(const IOobject& io, bool addZonesAndModifiers);

    // Destructor

        ~simpleTwoStrokeEngineMesh();


    // Member Functions

        // Edit
        //- Add valve and piston zones and modifiers
        void addMeshZones(){};

        //- Move and morph
        virtual bool update();

        //- Set boundary velocities
        void setBoundaryVelocity(volVectorField& U){};
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
