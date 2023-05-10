/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "MEPDFstochasticField.H"
#include "fvCFD.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(MEPDFstochasticField, 0);
    defineRunTimeSelectionTable(MEPDFstochasticField, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MEPDFstochasticField::MEPDFstochasticField
(
    const psiReactionThermo& thermo,
    const PtrList<gasHThermoPhysics>& gasProperties,
    label fieldIndex
)
:

    fieldIndex_(fieldIndex),

    thermo_(thermo),
    gasProperties_(gasProperties),
    mesh_(thermo.p().mesh()),

    pMEPDF_
    (
        IOobject
        (
            "pMEPDF" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    MEPDFY_(thermo.composition().Y().size()),
    pMEPDFY_(thermo.composition().Y().size()),

    pMEPDFZ_
    (
        IOobject
        (
            "pMEPDFZ" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh().lookupObject<volScalarField>("Z")
        // set proper boundary types
    ),

    MEPDFZ_
    (
        IOobject
        (
            "MEPDFZ" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh().lookupObject<volScalarField>("Z")
        // set proper boundary types
    ),

    MEPDFT_
    (
        IOobject
        (
            "MEPDFT" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh().lookupObject<volScalarField>("T")
    ),

    MEPDFCp_
    (
        IOobject
        (
            "MEPDFCp" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh(),
        dimensionedScalar("zero", dimEnergy/dimMass/dimTemperature, 0.0)
    ),
    pMEPDFh_
    (
        IOobject
        (
            "pMEPDFh" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        MEPDFhBoundaryTypes()
    ),

    MEPDFh_
    (
        IOobject
        (
            "MEPDFh" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.he().mesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        MEPDFhBoundaryTypes()
    ),

    MEPDFrho_
    (
        IOobject
        (
            "MEPDFrho" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh(),
        dimensionedScalar("zero", dimDensity, 0.0)
    ),

    MEPDFRR_(thermo.composition().Y().size()),

    MEPDFQ_
    (
        IOobject
        (
            "MEPDFQ" + Foam::name(fieldIndex),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.p().mesh(),
        dimensionedScalar("zero", dimDensity*dimEnergy/dimTime/dimMass, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )

{

    initialize();
    initializeThermo();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::MEPDFstochasticField::~MEPDFstochasticField()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
