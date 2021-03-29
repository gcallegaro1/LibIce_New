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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::scalarDissipationRate> Foam::scalarDissipationRate::New
(
    const volScalarField& Imarker,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& ChiAvg,
    const volScalarField& alpha,
    const volScalarField& beta,
    volScalarField& XSt,
    const volVectorField& U,
    const scalar& stoichiometricMixtureFraction,
    const Time& runTime,
    dictionary dict
)
{

    const word corrType(dict.lookup("scalarDissipationRateModel"));

    Info<< "Selecting scalar dissipation rate model " << corrType << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(corrType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalIOErrorIn
        (
            "scalarDissipationRate::New(const hhuCombustionThermo&)",
            dict
        )   << "Unknown scalarDissipationRate type "
            << corrType << nl << nl
            << "Valid scalarDissipationRate types are :" << endl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    return autoPtr<scalarDissipationRate>(cstrIter()(Imarker, rho, Z, Z2, ChiAvg, alpha, beta, XSt, U, stoichiometricMixtureFraction, runTime, dict));
}




// ************************************************************************* //
