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
    simpleOpposedEnginePiston

Description

SourceFiles
    simpleOpposedEnginePiston.C

\*---------------------------------------------------------------------------*/

#ifndef simpleOpposedEnginePiston_H
#define simpleOpposedEnginePiston_H

#include "polyPatchID.H"
#include "coordinateSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Class forward declarations
class polyMesh;
class engineTime;

/*---------------------------------------------------------------------------*\
                           Class simpleOpposedEnginePiston Declaration
\*---------------------------------------------------------------------------*/

class simpleOpposedEnginePiston
{
    // Private data

        //- Reference to engine mesh
        const polyMesh& mesh_;

        //- Reference to engine database
        const engineTime& engineDB_;

        //- Piston 1 patch
        polyPatchID patch1ID_;
        
        //- Piston 2 patch
        polyPatchID patch2ID_;

        //- Coordinate system piston 1
        autoPtr<coordinateSystem> csPtr1_;
        
        //- Coordinate system piston 2
        autoPtr<coordinateSystem> csPtr2_;


        // Piston layering data

            //- Min layer thickness
            const scalar minLayer_;

            //- Max layer thickness
            const scalar maxLayer_;

            //- Min Max layer thickness for grading
            scalar minMaxLayer_;
            
            //- Max Max layer thickness for grading
            scalar maxMaxLayer_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        simpleOpposedEnginePiston(const simpleOpposedEnginePiston&);

        //- Disallow default bitwise assignment
        void operator=(const simpleOpposedEnginePiston&);


public:

    // Static data members


    // Constructors

        //- Construct from components
        simpleOpposedEnginePiston
        (
            const polyMesh& mesh,
            const word& piston1PatchName,
            const word& piston2PatchName,
            const autoPtr<coordinateSystem>& piston1CS,
            const autoPtr<coordinateSystem>& piston2CS,
            const scalar minLayer,
            const scalar maxLayer,
            const scalar minMaxLayer = 0,
            const scalar maxMaxLayer = 0
        );

        //- Construct from dictionary
        simpleOpposedEnginePiston
        (
            const polyMesh& mesh,
            const dictionary& dict
        );


    // Destructor - default


    // Member Functions

        //- Return coordinate system of piston 1
        const coordinateSystem& cs1() const
        {
            return csPtr1_();
        }
        
        //- Return coordinate system of piston 2
        const coordinateSystem& cs2() const
        {
            return csPtr2_();
        }

        //- Return ID of piston 1 patch
        const polyPatchID& patch1ID() const
        {
            return patch1ID_;
        }
        
        //- Return ID of piston 2 patch
        const polyPatchID& patch2ID() const
        {
            return patch2ID_;
        }

        // Piston layering thickness

            scalar minLayer() const
            {
                return minLayer_;
            }

            scalar maxLayer() const
            {
                return maxLayer_;
            }


            scalar minMaxLayer() const
            {
                return minMaxLayer_;
            }

            scalar maxMaxLayer() const
            {
                return maxMaxLayer_;
            }

        //- Write dictionary
        void writeDict(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
