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

#include "noScalarDissipationRate.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace scalarDissipationRateModels
{
    defineTypeNameAndDebug(noScalarDissipationRate, 0);

    addToRunTimeSelectionTable
    (
        scalarDissipationRate,
        noScalarDissipationRate,
        dictionary
    );
}
}

// Distance to face tolerance for getNearest

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::noScalarDissipationRate::noScalarDissipationRate
(
    const volScalarField& Imarker,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& ChiAvg,
    const volVectorField& U,
    const scalar& stoichiometricMixtureFraction,
    const Time& runTime,
    dictionary dict
)
:
    scalarDissipationRate(Imarker, rho, Z, Z2, ChiAvg, U, stoichiometricMixtureFraction, runTime, dict)

{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::noScalarDissipationRate::~noScalarDissipationRate()
{}




// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

    // compute the denominator to estimate stoichiometric scalarDissipationRate
Foam::scalar Foam::scalarDissipationRateModels::noScalarDissipationRate::denominatorForChiMean(const Foam::label& celli) const
{
    return GREAT;

}


Foam::scalar Foam::scalarDissipationRateModels::noScalarDissipationRate::ChiStMean(const Foam::volScalarField& ChiSt) const
{
        return 0;
}

Foam::scalar Foam::scalarDissipationRateModels::noScalarDissipationRate::ChiStMean(const Foam::volScalarField& ChiSt, const boolList&) const
{
        return 0;
}

Foam::scalarField Foam::scalarDissipationRateModels::noScalarDissipationRate::ChiZ(const Foam::scalarField& Z, const scalar& chiZst) const
{
    scalarField chiz(Z.size(), 0.0);

    return chiz;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// ************************************************************************* //
