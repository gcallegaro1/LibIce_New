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

#include "Pitsch.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace scalarDissipationRateModels
{
    defineTypeNameAndDebug(Pitsch, 0);

    addToRunTimeSelectionTable
    (
        scalarDissipationRate,
        Pitsch,
        dictionary
    );
}
}

// Distance to face tolerance for getNearest

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::Pitsch::Pitsch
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
    fz_(0),
    minChiSt_(1e-2),
    useApproximatedPow_(coeffsDict_.lookupOrDefault("useApproximatedPow",false))

{

    Info << "Foam::scalarDissipationRateModels::Pitsch::Pitsch, stoichiometric mixture fraction is = " << stoichiometricMixtureFraction_ << endl;

    if(coeffsDict_.found("minChiSt"))
    {
        minChiSt_ = readScalar(coeffsDict_.lookup("minChiSt")); 
    }    
    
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

    deltaZArray_.setSize(zArray_.size() - 1);

    for(label i = 1; i < zArray_.size(); i++)
    {
        deltaZArray_[i-1] = zArray_[i] - zArray_[i-1];
    }

    fz_.setSize(zArray_.size());



}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::Pitsch::~Pitsch()
{}




// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::scalarDissipationRateModels::Pitsch::fz(scalar z) const
{

/*
    if(maxZ_ < stoichiometricMixtureFraction_)
    {
        return 0;
    }
*/

    scalar result = -2.0 * sqr(z) * log(z/(maxZ_+SMALL));

    return max(result, SMALL);

    return result;

}

// compute the denominator to estimate stoichiometric scalarDissipationRate
void Foam::scalarDissipationRateModels::Pitsch::computeFz()
{

    maxZ_ = max(Z_).value();

    forAll(fz_, i)
    {
        fz_[i] = fz(zArray_[i]);
    }
}


// compute the denominator to estimate stoichiometric scalarDissipationRate
Foam::scalar Foam::scalarDissipationRateModels::Pitsch::denominatorForChiMean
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

        //den += 0.5 * (fback + ffwd) * (zArray_[i] - zArray_[i-1]);
        //norm += 0.5 * (pdfBack + pdfFwd) * (zArray_[i] - zArray_[i-1]);

        den += 0.5 * (fback + ffwd) * (deltaZArray_[i-1]);
        norm += 0.5 * (pdfBack + pdfFwd) * (deltaZArray_[i-1]);


    }

    scalar result = den/((fZst+SMALL)*(norm+VSMALL));

    return result;

}

void  Foam::scalarDissipationRateModels::Pitsch::computeChiSt()
{

    forAll(XSt_, celli)
    {
        if(alpha_[celli] < 499. && beta_[celli] < 499.)
        {
            scalar den = denominatorForChiMean(alpha_[celli], beta_[celli]);
            if(den > VSMALL)
            {
                XSt_[celli] = ChiAvg_[celli]/den;
            }
        }
        else
        {
            XSt_[celli] = 0;
        }
    }

    XSt_.correctBoundaryConditions();

}

Foam::scalar Foam::scalarDissipationRateModels::Pitsch::ChiStMean(const Foam::volScalarField& ChiSt) const
{

    maxZ_ = max(Z_).value();


    scalar num = 0.0;
    scalar den = 0.0;

    scalar numAll = 0.0;
    scalar denAll = 0.0;

    if(max(Z_).value() < 1e-10)
    {
        return 0;
    }

    forAll(Z_, celli)
    {

        if
        (
            (Z_[celli] > 0.5 * stoichiometricMixtureFraction_)
            &&
            (Z_[celli] < 1.5 * stoichiometricMixtureFraction_)
            &&
            alpha_[celli] < 499.
            &&
            beta_[celli] < 499.
        )
        {


//            scalar PDF = pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_);


            scalar PDF = 
                            useApproximatedPow_
                            ?
                            fastPdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_)
                            :
                            pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_);
                            
            if
            (

                PDF > VSMALL
                &&
                ChiSt[celli] > SMALL
            )
            {

                scalar t1 = Imarker_[celli] * rho_[celli] / Beta(alpha_[celli], beta_[celli]) * PDF * Z_.mesh().V()[celli];
                scalar denTerm = sqrt(ChiSt[celli]) * t1;

                den += denTerm;
                num += denTerm * ChiSt[celli];

            }
        }
    }

    reduce(num, sumOp<scalar>());
    reduce(den, sumOp<scalar>());

    Info << "Pitsch::ChiStMean = " << num/(den+VSMALL) << endl;

//    return numAll/(denAll+VSMALL);

    return max(minChiSt_, num/(den+VSMALL));
}

Foam::scalar Foam::scalarDissipationRateModels::Pitsch::ChiStMean(const Foam::volScalarField& ChiSt, const boolList& sprayCells) const
{

    maxZ_ = max(Z_).value();

    scalar num = 0.0;
    scalar den = 0.0;

    const fvMesh& mesh = Z_.mesh();

//    if(max(Z_).value() < minZ_)


    if(max(Z_).value() < 1e-10)
    {
        return 0;
    }

    //label nRemovedFromChi = 0;

    forAll(Z_, celli)
    {
    
        if
        (
            (Z_[celli] > 0.5 * stoichiometricMixtureFraction_)
            &&
            (Z_[celli] < 1.5 * stoichiometricMixtureFraction_)
            &&
            !sprayCells[celli]
            &&
            alpha_[celli] < 499.
            &&
            beta_[celli] < 499.
            &&
            ChiSt[celli] > SMALL
        )
        {
        
            scalar PDF = 
                            useApproximatedPow_
                            ?
                            fastPdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_)
                            :
                            pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_);


            scalar t1 = Imarker_[celli] * rho_[celli] / Beta(alpha_[celli], beta_[celli]) * PDF * mesh.V()[celli];

            //scalar denTerm = pow(max(ChiSti, 0.0), 0.5) * t1;
            scalar denTerm = sqrt(ChiSt[celli]) * t1;

            den += denTerm  ;
            num += denTerm * ChiSt[celli];

        }

    }

    //reduce(nRemovedFromChi, sumOp<scalar>());

    //Info << "Removed from Chi calculation " << nRemovedFromChi << " cells" << endl;
    Info << "Pitsch::ChiStMean = " << num/(den+VSMALL) << endl;
    reduce(num, sumOp<scalar>());
    reduce(den, sumOp<scalar>());

    return max(minChiSt_, num/(den+VSMALL));
}

Foam::scalarField Foam::scalarDissipationRateModels::Pitsch::ChiZ(const Foam::scalarField& Z, const scalar& chiZst) const
{
    
    Info << "Pitsch::ChiZ, computing with chiZst = " << chiZst << endl;

    maxZ_ = max(Z_).value();

    maxZ_ = max(maxZ_, 1.02*stoichiometricMixtureFraction_);
    

    //Info << "Pitsch::ChiZ, maxZ = " << maxZ_ << ", zst = " << stoichiometricMixtureFraction_ << endl;

    scalarField chiz(Z.size(), 0.0);

    scalar fzst = fz(stoichiometricMixtureFraction_);
//    scalar fzst = fz(min(stoichiometricMixtureFraction_, maxZ_));


    forAll(chiz, i)
    {
//        if(Z[i] > 1e-10)
        if(Z[i] > 1e-5)
        {
            if(fzst > SMALL)
            {
                chiz[i] = chiZst * fz(Z[i])/fzst;
            }
            else
            {
                chiz[i] = 0.0;
            }
        }
        else
        {
            chiz[i] = 0.0;
        }
    }

    //Pout << "Pitsch::ChiZ, chiz max = " << max(chiz) << endl;

    return chiz;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// ************************************************************************* //
