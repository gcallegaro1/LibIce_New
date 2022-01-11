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
    Foam::opposedEnginePiston

Description
    Foam::opposedEnginePiston

SourceFiles
    opposedEnginePiston.C

\*---------------------------------------------------------------------------*/

#ifndef opposedEnginePiston_H
#define opposedEnginePiston_H

#include "polyPatchID.H"
#include "coordinateSystem.H"
#include "simpleOpposedEnginePiston.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes
class polyMesh;
class engineTime;

/*---------------------------------------------------------------------------*\
                           Class opposedEnginePiston Declaration
\*---------------------------------------------------------------------------*/

class opposedEnginePiston
:
    public simpleOpposedEnginePiston
{
    // Private data

        //- Name of piston 1 point set
        word piston1PointSetName_;

        //- Name of piston 1 face set
        word piston1FaceSetName_;

        //- Name of piston 1 cell set
        word piston1CellSetName_;
        
        //- Name of piston 2 point set
        word piston2PointSetName_;

        //- Name of piston 2 face set
        word piston2FaceSetName_;

        //- Name of piston 2 cell set
        word piston2CellSetName_;


        //- Bowl in piston 1 patch
        polyPatchID bowlInPiston1PatchID_;
        
        //- Bowl in piston 2 patch
        polyPatchID bowlInPiston2PatchID_;

        //- Bowl in cylinder patch
        polyPatchID bowlInCylinderPatchID_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        opposedEnginePiston(const opposedEnginePiston&);

        //- Disallow default bitwise assignment
        void operator=(const opposedEnginePiston&);


public:

    // Static data members


    // Constructors

        //- Construct from components
        opposedEnginePiston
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
        );

        //- Construct from dictionary
        opposedEnginePiston
        (
            const polyMesh& mesh,
            const dictionary& dict
        );


    // Destructor - default


    // Member Functions

        const word& piston1PointSetName() const
        {
            return piston1PointSetName_;
        }

        const word& piston1FaceSetName() const
        {
            return piston1FaceSetName_;
        }

        const word& piston1CellSetName() const
        {
            return piston1CellSetName_;
        }

        const polyPatchID& bowlInPiston1PatchID() const
        {
                return bowlInPiston1PatchID_;
        }
        
        const word& piston2PointSetName() const
        {
            return piston2PointSetName_;
        }

        const word& piston2FaceSetName() const
        {
            return piston2FaceSetName_;
        }

        const word& piston2CellSetName() const
        {
            return piston2CellSetName_;
        }

        const polyPatchID& bowlInPiston2PatchID() const
        {
                return bowlInPiston2PatchID_;
        }

        const polyPatchID& bowlInCylinderPatchID() const
        {
            return bowlInCylinderPatchID_;
        }


        //- Write dictionary
        void writeDict(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
