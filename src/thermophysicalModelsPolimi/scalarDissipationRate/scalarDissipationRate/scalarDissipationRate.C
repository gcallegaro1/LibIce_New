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

#include "scalarDissipationRate.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(scalarDissipationRate, 0);

    defineRunTimeSelectionTable(scalarDissipationRate, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRate::scalarDissipationRate
(
    const volScalarField& Imarker,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& ChiAvg,
    const volScalarField& alpha,
    const volScalarField& beta,
    volScalarField& Xst,
    const volVectorField& U,
    const scalar& stoichiometricMixtureFraction,
    const Time& runTime,
    dictionary dict
)
:
    Imarker_(Imarker),
    rho_(rho),
    Z_(Z),
    Z2_(Z2),
    ChiAvg_(ChiAvg),

    alpha_(alpha),
    beta_(beta),

    U_(U),

    stoichiometricMixtureFraction_(stoichiometricMixtureFraction),

    runTime_(runTime),
    dict_(dict),

    XSt_(Xst)

{
    
    Info << "Foam::scalarDissipationRate::scalarDissipationRate, stoichiometricMixtureFration = " << stoichiometricMixtureFraction_ << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRate::~scalarDissipationRate()
{}


// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * //



// ************************************************************************* //
