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

#include "newDefinedPSRflameletLibrary.H"
#include "zeroGradientFvPatchFields.H"

void Foam::newDefinedPSRflameletLibrary::RRi
(
    const scalar& deltaT,
    volScalarField& pvS,
    PtrList<volScalarField>& RRi,
    PtrList<volScalarField>& RROi,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y
) const
{

    // Reset to zero the reaction rates
    forAll(RRi,i)
    {
        RRi[i] = 0.0;
    }

    forAll(RROi, i)
    {
        RROi[i] = 0.0;
    }

    pvS = pvSource
    (
        deltaT,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        pvS, // Not used in the function
        pvS // Not used in the function
    );

    forAll(Z, celli)
    {
        const scalarList interpData = interpolate
        (
            scalarList
            {
                p[celli], 
                Tu[celli],
                phi()[celli], 
                egrStar()[celli], 
                C[celli]
            },
            VirtualSpecies_
        );

        // Virtual species reaction rates
        scalarList Y1(Y.size(), 0.0);
        Y1[fuelIndexes_[0]] = interpData[virtualIndexing::fuel];
        Y1[o2Index_] = interpData[virtualIndexing::O2];
        Y1[n2Index_]  = interpData[virtualIndexing::N2];
        Y1[co2Index_] = interpData[virtualIndexing::CO2];
        Y1[h2oIndex_] = interpData[virtualIndexing::H2O];
        Y1[h2Index_]  = interpData[virtualIndexing::H2];
        Y1[coIndex_]  = interpData[virtualIndexing::CO];

        forAll(RRi, i)
        {
            RRi[i][celli] = rho.oldTime()[celli]*(Y1[i] - Y[i][celli])/deltaT;
        }
    }
}



