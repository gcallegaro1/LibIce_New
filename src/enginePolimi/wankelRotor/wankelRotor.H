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
    wankelRotor

Description

SourceFiles
    wankelRotor.C

\*---------------------------------------------------------------------------*/

#ifndef wankelRotor_H
#define wankelRotor_H

#include "polyPatchID.H"
#include "coordinateSystem.H"
#include "rotaryWankel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Class forward declarations
class polyMesh;
class engineTime;
class rotaryWankel;
/*---------------------------------------------------------------------------*\
                           Class wankelRotor Declaration
\*---------------------------------------------------------------------------*/

class wankelRotor
{
    // Private data

        //- Reference to engine mesh
        const polyMesh& mesh_;

        //- Reference to engine database
        const rotaryWankel& engineDB_;

        //- Rotor patch
        polyPatchID rotorPatchID_;

        //- Stator patch
        polyPatchID statorPatchID_;

        //- Coordinate system
        autoPtr<coordinateSystem> csPtr_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        wankelRotor(const wankelRotor&);

        //- Disallow default bitwise assignment
        void operator=(const wankelRotor&);


public:

    // Static data members


    // Constructors

        //- Construct from components
        wankelRotor
        (
            const polyMesh& mesh,
            const word& rotorPatchName,
            const word& statorPatchName,
            const autoPtr<coordinateSystem>& shaftCS
        );

        //- Construct from dictionary
        wankelRotor
        (
            const polyMesh& mesh,
            const dictionary& dict
        );


    // Destructor - default


    // Member Functions

        //- Return coordinate system
        const coordinateSystem& cs() const
        {
            return csPtr_();
        }

        //- Return ID of rotor patch
        const polyPatchID& rotorPatchID() const
        {
            return rotorPatchID_;
        }

        //- Return ID of rotor patch
        const polyPatchID& statorPatchID() const
        {
            return statorPatchID_;
        }

        //- Write dictionary
        void writeDict(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
