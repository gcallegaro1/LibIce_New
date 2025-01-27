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
    Foam::enginePortSTLBank

Description
    A list of valve STL surfaces.

\*---------------------------------------------------------------------------*/

#ifndef enginePortSTLBank_H
#define enginePortSTLBank_H

#include "PtrList.H"
#include "enginePortSTL.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class enginePortSTLBank Declaration
\*---------------------------------------------------------------------------*/

class enginePortSTLBank
:
    public PtrList<enginePortSTL>
{
public:

    // Constructors

        //- Construct from Istream
        enginePortSTLBank
        (
            const scalar& cycleDuration,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& constantName,
            const fileName& globalCaseName,
            const fileName& controlDictName,
            Istream& is
        )
        {
            PtrList<entry> portEntries(is);

            setSize(portEntries.size());

            forAll(portEntries, portI)
            {
                set
                (
                    portI,
                    new enginePortSTL
                    (
                        portEntries[portI].keyword(),
                        cycleDuration,
                        portEntries[portI].dict(),
                        rootPath,
                        caseName,
                        constantName,
                        globalCaseName,
                        controlDictName
                    )
                );
            }
        }

        //- Disallow default bitwise copy construction
        enginePortSTLBank(const enginePortSTLBank&) = delete;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const enginePortSTLBank&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
