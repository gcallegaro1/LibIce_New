/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2018 OpenFOAM Foundation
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

#include "opposedFreePiston.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(opposedFreePiston, 0);
    addToRunTimeSelectionTable(engineTime, opposedFreePiston, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::opposedFreePiston::opposedFreePiston
(
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    engineTime
    (
        name,
        rootPath,
        caseName,
        systemName,
        constantName
    ),
    piston1PositionTime_
    (
        Function1<scalar>::New("piston1PositionTime", dict_)
    ),
    piston2PositionTime_
    (
        Function1<scalar>::New("piston2PositionTime", dict_)
    ),
    rpm_
    (
        dimensionedScalar("rpm", dimless/dimTime, 1.0/6.0)
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::opposedFreePiston::theta() const
{
    return value();
}


Foam::word Foam::opposedFreePiston::unit() const
{
    return " s";
}


Foam::scalar Foam::opposedFreePiston::deltaTheta() const
{
    return deltaTValue();
}

Foam::scalar Foam::opposedFreePiston::piston1Position(const scalar theta) const
{
    return piston1PositionTime_->value(theta);
}

Foam::scalar Foam::opposedFreePiston::piston2Position(const scalar theta) const
{
    return piston2PositionTime_->value(theta);
}

Foam::scalar Foam::opposedFreePiston::pistonPosition(const scalar theta) const
{
    return piston1Position(theta);
}

// ************************************************************************* //
