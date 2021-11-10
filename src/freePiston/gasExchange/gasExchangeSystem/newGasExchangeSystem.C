/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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

Description

\*---------------------------------------------------------------------------*/

#include "error.H"
#include "gasExchangeSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

autoPtr<gasExchangeSystem> gasExchangeSystem::New
(
    const psiReactionThermo& ct,
    const freePistonLinearGenerator& engineDB
)
{
    word gasExchangeSystemTypeName;

    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
            ct.T().time().constant(),
            ct.T().db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    dictionary splitCycleDict(engineGeometry.subDict("freePiston"));

    splitCycleDict.lookup("gasExchangeSystem") >> gasExchangeSystemTypeName;

    Info<< "Selecting gasExchangeSystem "
         << gasExchangeSystemTypeName << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(gasExchangeSystemTypeName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalError
            << "gasExchangeSystem::New(const dictionary&) : " << endl
            << "    unknown gasExchangeSystemType type "
            << gasExchangeSystemTypeName
            << ", constructor not in hash table" << endl << endl
            << "    Valid gasExchangeSystem types are :" << endl;
        Info<< dictionaryConstructorTablePtr_->toc() << abort(FatalError);
    }

    return autoPtr<gasExchangeSystem>(cstrIter()(engineGeometry, ct, engineDB));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
