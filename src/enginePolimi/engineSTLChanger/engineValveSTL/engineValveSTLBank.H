/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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
    Foam::engineValveSTLBank

Description
    A list of valve STL surfaces.

\*---------------------------------------------------------------------------*/

#ifndef engineValveSTLBank_H
#define engineValveSTLBank_H

#include "PtrList.H"
#include "engineValveSTL.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class engineValveSTLBank Declaration
\*---------------------------------------------------------------------------*/

class engineValveSTLBank
:
    public PtrList<engineValveSTL>
{
public:

    // Constructors

        //- Construct from Istream
        engineValveSTLBank
        (
            const scalar& cycleDuration,
            const fileName& constantFolderPath,
            Istream& is
        )
        {
            PtrList<entry> valveEntries(is);

            setSize(valveEntries.size());

            forAll(valveEntries, valveI)
            { 
                set
                (
                    valveI,
                    new engineValveSTL
                    (
                        valveEntries[valveI].keyword(),
                        cycleDuration,
                        valveEntries[valveI].dict(),
                        constantFolderPath
                    )
                );
            }
        }

        //- Disallow default bitwise copy construction
        engineValveSTLBank(const engineValveSTLBank&) = delete;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const engineValveSTLBank&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
