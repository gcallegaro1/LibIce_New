/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "laminarFlameSpeed.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(laminarFlameSpeed, 0);

    defineRunTimeSelectionTable(laminarFlameSpeed, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::laminarFlameSpeed::laminarFlameSpeed
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,    
    const volScalarField& Z    
)
:
    fuel_(dict.lookup("fuel")),
    Tu_(Tu),
    p_(p),
    Z_(Z)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::laminarFlameSpeed::~laminarFlameSpeed()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::laminarFlameSpeed::getFromTable
(
    const word& tabDataName
) const
{

    WarningInFunction
            << "Trying to retrive '" << tabDataName 
            << "' field with a laminarFlameSpeed class which does not support "
            << "'getFromTable(...)' function!" << nl
            << "Returning a dimless field initialized at 0!" << endl;

    tmp<volScalarField> tabData
    (
        new volScalarField
        (
            IOobject
            (
                tabDataName,
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar(tabDataName, dimless, 0.0)
        )
    );

    return tabData;
}

// ************************************************************************* //
