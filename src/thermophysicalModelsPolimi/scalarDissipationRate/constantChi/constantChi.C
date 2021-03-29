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

#include "constantChi.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace scalarDissipationRateModels
    {
        defineTypeNameAndDebug(constantChi, 0);

        addToRunTimeSelectionTable
        (
            scalarDissipationRate,
            constantChi,
            dictionary
        );
    }
}

// Distance to face tolerance for getNearest

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::constantChi::constantChi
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
    epsilon_(readScalar(coeffsDict_.lookup("epsilon"))),
    N_(readLabel(coeffsDict_.lookup("N"))),
    M_(readLabel(coeffsDict_.lookup("M"))),
    ChiVal_(readScalar(coeffsDict_.lookup("constChi"))),
    fz_(0)

{
    scalar N[12];
    scalar delta[11];

    N[0] = epsilon_;
    N[1] = 1e-5;
    N[2] = 1e-4;
    N[3] = 1e-3;
    N[4] = 1e-2;
    N[5] = 1e-1;
    N[6] = 1.0 - N[5];
    N[7] = 1.0 - N[4];
    N[8] = 1.0 - N[3];
    N[9] = 1.0 - N[2];
    N[10] = 1.0 - N[1];
    N[11] = 1.0 - N[0];

    if(epsilon_ > N[0])
    {
        FatalErrorIn("Epsilon is too high, epsilon =") << epsilon_ << nl
                    << " it should be lower than " << N[0] << abort(FatalError);
    }

    for(label i = 0; i < 11; i++)
    {

        scalar nIntervals = N_;

        if(N[i+1] == N[6])
        {
            nIntervals = M_;
        }

        delta[i] = (N[i+1]-N[i])/nIntervals;

    }

    scalar curZIndex = 1;

    zArray_.setSize(curZIndex);
    zArray_[0] = epsilon_;

    for(label i = 0; i < 11; i++)
    {

        scalar curDelta = delta[i];
        label nIntervals = N_;

        if
        (
            (N[i+1] > 0.9 - SMALL)
            &&
            (N[i+1] < 0.9 + SMALL)

        )
        {
            nIntervals = M_;
        }

        for(label kk = 0; kk < nIntervals; kk++)
        {
            zArray_.setSize(curZIndex+1);
            zArray_[curZIndex] = zArray_[curZIndex-1] + curDelta;

            curZIndex++;
        }

    }

    fz_.setSize(zArray_.size());


}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::constantChi::~constantChi()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::scalarDissipationRateModels::constantChi::fz(scalar z) const
{

    if(maxZ_ < stoichiometricMixtureFraction_)
    {
        return 0;
    }

    scalar result = -2.0 * sqr(z) * log(z/(maxZ_+SMALL));

    return max(result, SMALL);

    return result;

}

// compute the denominator to estimate stoichiometric scalarDissipationRate
void Foam::scalarDissipationRateModels::constantChi::computeFz()
{

    maxZ_ = max(Z_).value();

    forAll(fz_, i)
    {
        fz_[i] = fz(zArray_[i]);
    }
}

// compute the denominator to estimate stoichiometric scalarDissipationRate
Foam::scalar Foam::scalarDissipationRateModels::constantChi::denominatorForChiMean
(
    scalar alpha,
    scalar beta
) const
{

    scalar fZst = fz(stoichiometricMixtureFraction_);

    scalar den = 0.0;
    scalar norm = 0.0;

    for(label i = 1; i < zArray_.size(); i++)
    {
        scalar pdfBack = pdf(alpha, beta, zArray_[i-1]);
        scalar pdfFwd = pdf(alpha, beta, zArray_[i]);

        scalar fback = pdfBack * fz_[i-1];
        scalar ffwd = pdfFwd * fz_[i];

        den += 0.5 * (fback + ffwd) * (zArray_[i] - zArray_[i-1]);
        norm += 0.5 * (pdfBack + pdfFwd) * (zArray_[i] - zArray_[i-1]);
    }

    scalar result = den/(fZst+SMALL)/(norm+VSMALL);

    return result;

}

void  Foam::scalarDissipationRateModels::constantChi::computeChiSt()
{

    forAll(XSt_, celli)
    {
        if(alpha_[celli] < 499. && beta_[celli] < 499.)
        {
            {
                XSt_[celli] = ChiVal_;
            }
        }
        else
        {
            XSt_[celli] = 0;
        }
    }

    XSt_.correctBoundaryConditions();

}

Foam::scalar Foam::scalarDissipationRateModels::constantChi::ChiStMean(const Foam::volScalarField& ChiSt) const
{

    maxZ_ = 1.0;

    return ChiVal_;
}

Foam::scalar Foam::scalarDissipationRateModels::constantChi::ChiStMean(const Foam::volScalarField& ChiSt, const boolList& sprayCells) const
{

    maxZ_ = 1.0;

    return ChiVal_;
}

Foam::scalarField Foam::scalarDissipationRateModels::constantChi::ChiZ(const Foam::scalarField& Z, const scalar& chiZst) const
{

    maxZ_ = max(Z_).value();

    scalarField chiz(Z.size(), 0.0);

    forAll(chiz, i)
    {
//        if(Z[i] > 1e-10)
        if(Z[i] > 1e-5)
        {
            scalar fzst = fz(stoichiometricMixtureFraction_);
            if(fzst > SMALL)
            {
                chiz[i] = chiZst * fz(Z[i])/fzst;
            }
            else
            {
                chiz[i] = 0.0;
            }
            if(chiz[i] > 1000.0)
            {
                Pout << "zi = " << Z[i] << ", fz = " << fz(Z[i]) << ", fzst = " << fz(stoichiometricMixtureFraction_) << ", zst = " << stoichiometricMixtureFraction_ << ", max Z = " << maxZ_ << endl;
            }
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
