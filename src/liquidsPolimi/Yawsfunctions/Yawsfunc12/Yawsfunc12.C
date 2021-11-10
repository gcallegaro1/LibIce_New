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

#include "Yawsfunc12.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace thermophysicalFunctions
{

    defineTypeNameAndDebug(Yawsfunc12, 0);
    addToRunTimeSelectionTable(thermophysicalFunction, Yawsfunc12, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::thermophysicalFunctions::Yawsfunc12::Yawsfunc12
(
    const scalar a,
    const scalar n,
    const scalar Tc
)
:
    a_(a),
    n_(n),
    Tc_(Tc)
{}

Foam::thermophysicalFunctions::Yawsfunc12::Yawsfunc12(const dictionary& dict)
:
    a_(readScalar(dict.lookup("a"))),
    n_(readScalar(dict.lookup("n"))),
    Tc_(readScalar(dict.lookup("Tc")))
{}


void Foam::thermophysicalFunctions::Yawsfunc12::write(Ostream& os) const
{
    writeEntry(os, "a", a_);
    writeEntry(os, "n", n_);
    writeEntry(os, "Tc", Tc_);
}



// ************************************************************************* //
