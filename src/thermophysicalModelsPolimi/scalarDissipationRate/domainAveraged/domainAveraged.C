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

#include "domainAveraged.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace scalarDissipationRateModels
{
    defineTypeNameAndDebug(domainAveraged, 0);

    addToRunTimeSelectionTable
    (
        scalarDissipationRate,
        domainAveraged,
        dictionary
    );
}
}

// Distance to face tolerance for getNearest

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::domainAveraged::domainAveraged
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
:
    scalarDissipationRate(Imarker, rho, Z, Z2, ChiAvg, alpha, beta, XSt, U, stoichiometricMixtureFraction, runTime, dict),

    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    zValuesForChi_(coeffsDict_.lookup("zValuesForChi")),
    ChiValues_(zValuesForChi_.size(), 0),
    zEffectiveValuesForChi_(zValuesForChi_),
    ChiEffectiveValues_(zValuesForChi_,0),
    fz_(0)

{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::domainAveraged::~domainAveraged()
{}




// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::scalarDissipationRateModels::domainAveraged::fz(scalar z) const
{

    scalar result = interpolateXY(z, zEffectiveValuesForChi_, ChiEffectiveValues_);

    return result;

}

// compute the denominator to estimate stoichiometric scalarDissipationRate
void Foam::scalarDissipationRateModels::domainAveraged::computeFz()
{
}


// compute the denominator to estimate stoichiometric scalarDissipationRate
Foam::scalar Foam::scalarDissipationRateModels::domainAveraged::denominatorForChiMean
(
    scalar alpha,
    scalar beta
) const
{

    return 0;

}

void  Foam::scalarDissipationRateModels::domainAveraged::computeChiSt()
{



}

Foam::scalar Foam::scalarDissipationRateModels::domainAveraged::ChiStMean(const Foam::volScalarField& ChiSt) const
{

    const fvMesh& mesh = Z_.mesh();
    scalar maxZ = max(Z_).value();

    ChiValues_ = 0.0;
    scalarField massInZ(ChiValues_.size(), 0.0);
    labelList nCellsInZ(ChiValues_.size(), 0);

    forAll(rho_, celli)
    {

        forAll(ChiValues_, i)
        {
            if(i == 0)
            {
                if
                (
                    (
                        Z_[celli]
                        <
                        (
                            zValuesForChi_[0] + 0.5 *
                            (
                                zValuesForChi_[1]
                                - zValuesForChi_[0]
                            )
                        )
                    )
                )
                {
                    ChiValues_[i] += Imarker_[celli]*ChiAvg_[celli] * rho_[celli] * mesh.V()[celli];
                    massInZ[i] += Imarker_[celli]*rho_[celli] * mesh.V()[celli];
                    nCellsInZ[i]++;
                }
            }
            else if(i > 0 && i < zValuesForChi_.size() - 1)
            {
                if
                (
                    (
                        Z_[celli]
                        >=
                        (
                            zValuesForChi_[i]
                            -
                            0.5
                            *
                            (
                                zValuesForChi_[i]
                              - zValuesForChi_[i-1]
                            )
                        )
                    )
                    &&
                    (
                        Z_[celli]
                        <
                        (
                                zValuesForChi_[i]
                                +
                                0.5
                                *
                                (
                                zValuesForChi_[i+1]
                                  - zValuesForChi_[i]
                                )
                        )
                    )
                )
                {
                        ChiValues_[i] += Imarker_[celli]*ChiAvg_[celli] * rho_[celli] * mesh.V()[celli];
                        massInZ[i] += Imarker_[celli]*rho_[celli] * mesh.V()[celli];
                        nCellsInZ[i]++;
                }

            }
            else
            {
                if
                (
                    (
                        Z_[celli]
                        >=
                        (
                            zValuesForChi_[i]
                            -
                            0.5
                            *
                            (
                                zValuesForChi_[i]
                                - zValuesForChi_[i-1]
                            )
                        )
                    )
                )
                {
                    ChiValues_[i] += Imarker_[celli]*ChiAvg_[celli] * rho_[celli] * mesh.V()[celli];
                    massInZ[i] += Imarker_[celli]*rho_[celli] * mesh.V()[celli];
                    nCellsInZ[i]++;
                }

            }
        }
    }

    reduce(ChiValues_, sumOp<scalarField>());
    reduce(massInZ, sumOp<scalarField>());
    reduce(nCellsInZ, sumOp<labelList>());

    ChiValues_ /= (massInZ+SMALL);
    ChiValues_[0] = 0.0;

/*
    forAll(ChiValues_, i)
    {
        if(i > 0 && zValuesForChi_[i] < maxZ)
        {
            Info << "z = " << zValuesForChi_[i] << ", Chi = " << ChiValues_[i]  << ", nCellsInZ = " << nCellsInZ[i] << endl;
        }
    }
*/

    label nFound = 0;
    forAll(nCellsInZ, i)
    {
        if(nCellsInZ[i] > 0)
        {
            nFound++;
        }
        if(zValuesForChi_[i] > maxZ)
        {
            nFound++;
        }
    }

    zEffectiveValuesForChi_.setSize(nFound,0);
    ChiEffectiveValues_.setSize(nFound,0);

    label curIndex = 0;

    forAll(nCellsInZ, i)
    {
        if(nCellsInZ[i] > 0)
        {
            zEffectiveValuesForChi_[curIndex] = zValuesForChi_[i];
            ChiEffectiveValues_[curIndex] = ChiValues_[i];
            curIndex++;
        }
        if(zValuesForChi_[i] > maxZ)
        {
            zEffectiveValuesForChi_[curIndex] = zValuesForChi_[i];
            ChiEffectiveValues_[curIndex] = 0.0;
            curIndex++;
        }
    }

//    Info << "zEffectiveValuesForChi_.size() = " << zEffectiveValuesForChi_.size() << ", ChiEffectiveValues_.size() = " << ChiEffectiveValues_.size() << endl;
//    scalar XSt = interpolateXY(stoichiometricMixtureFraction_, zValuesForChi_, ChiValues_);
    scalar XSt = interpolateXY(stoichiometricMixtureFraction_, zEffectiveValuesForChi_, ChiEffectiveValues_);

    return XSt;

}

Foam::scalar Foam::scalarDissipationRateModels::domainAveraged::ChiStMean(const Foam::volScalarField& ChiSt, const boolList& sprayCells) const
{

    return(ChiStMean(ChiSt));

}

Foam::scalarField Foam::scalarDissipationRateModels::domainAveraged::ChiZ(const Foam::scalarField& Z, const scalar& chiZst) const
{
    scalarField chiz(Z.size(), 0.0);

    forAll(chiz, i)
    {
        if(Z[i] > 1e-10)
        {
            chiz[i] = interpolateXY(Z[i], zEffectiveValuesForChi_, ChiEffectiveValues_);
        }
        else
        {
            chiz[i] = 0.0;
        }
    }

    return chiz;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// ************************************************************************* //
