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

#include "Yawsfunc9.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace thermophysicalFunctions
{
    defineTypeNameAndDebug(Yawsfunc9, 0);
    addToRunTimeSelectionTable(thermophysicalFunction, Yawsfunc9, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::thermophysicalFunctions::Yawsfunc9::Yawsfunc9
(
    const scalar a,
    const scalar n,
    const scalar Tc,
    const scalar M
)
:
    a_(a),
    n_(n),
    Tc_(Tc),
    M_(M)
{}

Foam::thermophysicalFunctions::Yawsfunc9::Yawsfunc9(const dictionary& dict)
:
    a_(readScalar(dict.lookup("a"))),
    n_(readScalar(dict.lookup("n"))),
    Tc_(readScalar(dict.lookup("Tc"))),
    M_(readScalar(dict.lookup("M")))
{}


void Foam::thermophysicalFunctions::Yawsfunc9::write(Ostream& os) const
{
    writeEntry(os, "a", a_);
    writeEntry(os, "n", n_);
    writeEntry(os, "Tc", Tc_);
    writeEntry(os, "M", M_);
}



// ************************************************************************* //
