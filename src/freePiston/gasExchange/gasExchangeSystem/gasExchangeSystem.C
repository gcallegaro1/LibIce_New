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
#include "runTimeSelectionTables.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(gasExchangeSystem, 0);

defineRunTimeSelectionTable(gasExchangeSystem, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
gasExchangeSystem::gasExchangeSystem
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const freePistonLinearGenerator& engineDB
)
:
    psiReactionThermo_(ct),
    engineTime_(engineDB),

    sMom_
    (
        IOobject
        (
            "sMomGE",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ct.p().mesh(),
        dimensionedVector("zero", dimDensity*dimVelocity/dimTime, vector::zero),
        zeroGradientFvPatchVectorField::typeName
    ),
    sMass_
    (
        IOobject
        (
            "sMassGE",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ct.p().mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    sH_
    (
        IOobject
        (
            "sHGE",
            engineDB.timeName(),
            ct.p().mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ct.p().mesh(),
        dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    sYi_(ct.composition().Y().size()),
    sYti_(ct.composition().Y().size())

{

    forAll(sYi_, ns)
    {
        sYi_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "sHGE",
                    engineDB.timeName(),
                    ct.p().mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                ct.p().mesh(),
                dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(sYti_, ns)
    {
        sYti_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "sGEYt"+Foam::name(ns),
                    engineDB.timeName(),
                    ct.p().mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                ct.p().mesh(),
                dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

}


// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

gasExchangeSystem::~gasExchangeSystem()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
