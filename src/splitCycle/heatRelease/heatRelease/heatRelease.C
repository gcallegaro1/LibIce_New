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
#include "heatRelease.H"
#include "runTimeSelectionTables.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(heatRelease, 0);

defineRunTimeSelectionTable(heatRelease, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
heatRelease::heatRelease
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const engineTime& engineDB,
    const scalar& stoichiometricMixtureFraction
)
:
    psiReactionThermo_(ct),
    engineTime_(engineDB),
    mesh_(ct.p().mesh()),

    qComb_
    (
        IOobject
        (
            "qCombHR",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    rrFuel_
    (
        IOobject
        (
            "rrFuelHR",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    rrAir_
    (
        IOobject
        (
            "rrAirHR",
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    rrProducts_
    (
        IOobject
        (
            "rrProductsHR",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    
    stoichiometricMixtureFraction_(stoichiometricMixtureFraction)

{}


// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

heatRelease::~heatRelease()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


Foam::scalar Foam::heatRelease::adjustCrankAngle(const scalar& theta)  const
{

    label curCycle = theta/360.0;
    scalar curTheta = theta - curCycle * 360.0;

    return curTheta;

}


} // End namespace Foam

// ************************************************************************* //
