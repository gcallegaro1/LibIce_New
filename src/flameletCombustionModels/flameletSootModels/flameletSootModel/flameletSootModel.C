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
#include "flameletSootModel.H"
#include "runTimeSelectionTables.H"
#include "fixedValueFvPatchFields.H"
#include "zeroGradientFvPatchFields.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(flameletSootModel, 0);

defineRunTimeSelectionTable(flameletSootModel, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
flameletSootModel::flameletSootModel
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& rho,
    const volScalarField& Chi
)
:
    psiReactionThermo_(ct),
    rho_(rho),
    Chi_(Chi),



    soot_
    (
        IOobject
        (
            "soot",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),

    nsoot_
    (
        IOobject
        (
            "nsoot",
            rho_.time().timeName(),
            rho_.mesh(),
//            IOobject::MUST_READ,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, 0, 0, 0, 0, 0), 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    fv_
    (
        IOobject
        (
            "fv",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    sootRR_
    (
        IOobject
        (
            "sootRR",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    rhosFvRR_
    (
        IOobject
        (
            "rhosFvRR",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    cNpRR_
    (
        IOobject
        (
            "cNpRR",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimMoles/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )

{

    volScalarField::Boundary& bnsoot = nsoot_.boundaryFieldRef();
    volScalarField::Boundary& bfv = fv_.boundaryFieldRef();

    forAll(nsoot_.boundaryField(), patchi)
    {
        forAll(nsoot_.boundaryField()[patchi], facei)
        {
            bnsoot[patchi][facei] = 0.0;
            bfv[patchi][facei] = 0.0;
        }

    }

}


// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

flameletSootModel::~flameletSootModel()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
