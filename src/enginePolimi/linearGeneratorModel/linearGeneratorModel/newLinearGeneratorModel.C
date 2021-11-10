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
#include "linearGeneratorModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

autoPtr<linearGeneratorModel> linearGeneratorModel::New
(
    const engineTime& engineDB
)
{
    word linearGeneratorModelTypeName;

    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
            engineDB.constant(),
            engineDB,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    engineGeometry.lookup("linearGeneratorModel") >> linearGeneratorModelTypeName;

    Info<< "Selecting linearGeneratorModel "
         << linearGeneratorModelTypeName << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(linearGeneratorModelTypeName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalError
            << "linearGeneratorModel::New(const dictionary&) : " << endl
            << "    unknown linearGeneratorModelType type "
            << linearGeneratorModelTypeName
            << ", constructor not in hash table" << endl << endl
            << "    Valid linearGeneratorModel types are :" << endl;
        Info<< dictionaryConstructorTablePtr_->toc() << abort(FatalError);
    }

    return autoPtr<linearGeneratorModel>(cstrIter()(engineGeometry));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
