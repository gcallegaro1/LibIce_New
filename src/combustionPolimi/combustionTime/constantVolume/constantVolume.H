/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2019 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::constantVolume

Description
    Manage time for combustion in constant-volume domains.

SourceFiles
    constantVolume.C

\*---------------------------------------------------------------------------*/

#ifndef constantVolume_H
#define constantVolume_H

#include "combustionTime.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class constantVolume Declaration
\*---------------------------------------------------------------------------*/

class constantVolume
:
    public combustionTime
{
    // Private Data

        //- Nothing

    // Private Member Functions

        //- Nothing


public:

    //- Runtime type information
    TypeName("constantVolume");


    // Constructors

        //- Construct from objectRegistry arguments
        constantVolume
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "combustionProperties"
        );

        //- Disallow default bitwise copy construction
        constantVolume(const constantVolume&) = delete;


    //- Destructor
    virtual ~constantVolume()
    {}


    // Member Functions

        // Access

            //- Return time unit
            virtual word unit() const;


        // Member Functions overriding the virtual functions in time

            //- Nothing


        // Edit

            //- Nothing


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const constantVolume&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
