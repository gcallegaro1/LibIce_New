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

#include "noNOxLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(noNOxLibrary, 0);

    addToRunTimeSelectionTable
    (
        NOxLibrary,
        noNOxLibrary,
        dictionary
    );

}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::noNOxLibrary::noNOxLibrary
(
    dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
)
:
    NOxLibrary(dict, T, fLibrary)

{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::noNOxLibrary::~noNOxLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

Foam::volScalarField Foam::noNOxLibrary::NOxSourceFromC
(
        const scalar& deltaT,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& C,
        const volScalarField& C2,
        const volScalarField& ChiSt,
        const volScalarField& Tu,
        const volScalarField& p,
        const volScalarField& rho,
        const volScalarField& normalizedNOx,
        const PtrList<volScalarField>& Y,
        const volScalarField& h,
        volScalarField& Sh
) const
{
    volScalarField pvDot
    (
        IOobject
        (
            "noNOxLibrary::pvNOxFromC",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    return pvDot;
}



Foam::volScalarField Foam::noNOxLibrary::NOxSourceFromNOx
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{
    volScalarField pvDot
    (
        IOobject
        (
            "noNOxLibrary::pvNOxFromNOx",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    return pvDot;
}



Foam::volScalarField Foam::noNOxLibrary::NOxMax
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& normalizedNOx,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{

    volScalarField maxC
    (
        IOobject
        (
            "noNOxLibrary::NOxMax",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, SMALL),
        fixedValueFvPatchScalarField::typeName
    );

    return maxC;
}


