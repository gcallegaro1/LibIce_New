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
    Foam::crankConRodPistonSTLBank

Description
    A list of valve STL surfaces.

\*---------------------------------------------------------------------------*/

#ifndef crankConRodPistonSTLBank_H
#define crankConRodPistonSTLBank_H

#include "PtrList.H"
#include "crankConRodPistonSTL.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class crankConRodPistonSTLBank Declaration
\*---------------------------------------------------------------------------*/

class crankConRodPistonSTLBank
:
    public PtrList<crankConRodPistonSTL>
{
public:

    // Constructors

        //- Construct from Istream
        crankConRodPistonSTLBank
        (
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& globalCaseName,
            const fileName& controlDictName,
            Istream& is
        )
        {
            PtrList<entry> pistonEntries(is);

            setSize(pistonEntries.size());

            forAll(pistonEntries, pistonI)
            {
                set
                (
                    pistonI,
                    new crankConRodPistonSTL
                    (
                        pistonEntries[pistonI].keyword(),
                        pistonEntries[pistonI].dict(),
                        rootPath,
                        caseName,
                        globalCaseName,
                        controlDictName
                    )
                );
            }
        }

        //- Disallow default bitwise copy construction
        crankConRodPistonSTLBank(const crankConRodPistonSTLBank&) = delete;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const crankConRodPistonSTLBank&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
