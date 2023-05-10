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

#include "PDFCombustionModel.H"
#include "multivariateSurfaceInterpolationScheme.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(PDFCombustionModel, 0);
    defineRunTimeSelectionTable(PDFCombustionModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFCombustionModel::PDFCombustionModel
(
    dictionary dict,
    const Time& T,
    PtrList<volScalarField>& Y,
    volScalarField& h,
    const volScalarField& Z,
    const volScalarField& rho,
    const psiReactionThermo& thermo,
    const compressible::momentumTransportModel& turbulence,
    const psiReactionThermophysicalTransportModel& thermophysicalTransport,
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
    label inertIndex
)
:
    dict_(dict),
    Time_(T),
    Y_(Y),
    h_(h),
    Z_(Z),
    rho_(rho),
    mvFields_(mvFields),
    thermo_(thermo),
    turbulence_(turbulence),
    thermophysicalTransport_(thermophysicalTransport),
    inertIndex_(inertIndex)
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PDFCombustionModel::~PDFCombustionModel()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
