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

#include "Peters.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace scalarDissipationRateModels
{
    defineTypeNameAndDebug(Peters, 0);

    addToRunTimeSelectionTable
    (
        scalarDissipationRate,
        Peters,
        dictionary
    );
}
}

// Distance to face tolerance for getNearest

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::Peters::Peters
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
    minChiSt_(1e-2)


{
    
    Info << "Foam::scalarDissipationRateModels::Peters::Peters, stoichiometric mixture fraction is = " << stoichiometricMixtureFraction_ << endl;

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
//    Info << "zarray[0] = " << zArray_[0] << endl;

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
//            Info << "curZIndex = " << curZIndex << ", curDelta = " << curDelta << ", nIntervals = " << nIntervals << endl;
        }

    }

    fz_.setSize(zArray_.size());

//    Info << "zArray_ = " << zArray_ << endl;


}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::scalarDissipationRateModels::Peters::~Peters()
{}




// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::scalarDissipationRateModels::Peters::fz(scalar z) const
{

    scalar result =
                    ::exp
                    (
                        -2.0
                        *
                        pow
                        (
                            erfcinv
                            (
                                2.0 * z
                            )
                            ,
                            2.0
                        )
                    );


    return result;

}

// compute the denominator to estimate stoichiometric scalarDissipationRate
void Foam::scalarDissipationRateModels::Peters::computeFz()
{
    forAll(fz_, i)
    {
        fz_[i] = fz(zArray_[i]);
    }
}


// compute the denominator to estimate stoichiometric scalarDissipationRate
Foam::scalar Foam::scalarDissipationRateModels::Peters::denominatorForChiMean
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

    scalar result = den/(fZst+VSMALL)/(norm+VSMALL);

    return result;

}

void  Foam::scalarDissipationRateModels::Peters::computeChiSt()
{
    
    Info << "stoich z =  " << stoichiometricMixtureFraction_  << endl;        
    
    forAll(XSt_, celli)
    {
        if
        (
            alpha_[celli] < 499. 
            && 
            beta_[celli] < 499.
            &&
            Z_[celli] > 1e-3
        )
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

    Info << "ChiSt max = " << max(XSt_).value() << " 1/s, ChiSt min = " <<  min(XSt_).value()   << endl;

}

Foam::scalar Foam::scalarDissipationRateModels::Peters::ChiStMean(const Foam::volScalarField& ChiSt) const
{
    scalar num = 0.0;
    scalar den = 0.0;

    scalar numAll = 0.0;
    scalar denAll = 0.0;

    const fvMesh& mesh = Z_.mesh();

//    if(max(Z_).value() < minZ_)

    if(max(Z_).value() < 1e-10)
    {
        return 0;
    }

    forAll(Z_, celli)
    {
        const scalar& Z = Z_[celli];
        const scalar& Z2 = Z2_[celli];
        const scalar& Imarker = Imarker_[celli];

        const scalar& ChiSti = ChiSt[celli];
        const scalar& rhoi = rho_[celli];
        const scalar& Vi = mesh.V()[celli];

        if
        (
            Z > minZ_
            &&
            alpha_[celli] < 499.
            &&
            beta_[celli] < 499.
        )
        {

        // beta1 and beta2 from Hasse Phd thesis, pp.44, formulas 4.8 and 4.9

            scalar PDF = pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_);


            if
            (

                (Z_[celli] > 0.5 * stoichiometricMixtureFraction_)
                &&
                (Z_[celli] < 1.5 * stoichiometricMixtureFraction_)
                &&
                PDF > VSMALL
            )
            {

                scalar t1 = Imarker * rhoi / Beta(alpha_[celli], beta_[celli]) * pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_) * Vi;

                scalar denTerm = pow(max(ChiSti, 0.0), 0.5) * t1;

                den += denTerm  ;
                num += denTerm * max(ChiSti, 0.0);


//                num += pow(max(ChiSti, 0.0), 1.5) * t1  ;
//                den += pow(max(ChiSti, 0.0), 0.5) * t1  ;

            }

            scalar t1All = Imarker * rhoi / Beta(alpha_[celli], beta_[celli]) * pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_) * Vi;

            scalar denTermAll = pow(max(ChiSti, 0.0), 0.5) * t1All;

            denAll += denTermAll  ;
            numAll += denTermAll * max(ChiSti, 0.0);


        }

    }

    reduce(num, sumOp<scalar>());
    reduce(den, sumOp<scalar>());

    return max(minChiSt_, num/(den+VSMALL));

}

Foam::scalar Foam::scalarDissipationRateModels::Peters::ChiStMean(const Foam::volScalarField& ChiSt, const boolList& sprayCells) const
{
    scalar num = 0.0;
    scalar den = 0.0;

    const fvMesh& mesh = Z_.mesh();

//    if(max(Z_).value() < minZ_)


    if(max(Z_).value() < 1e-10)
    {
        return 0;
    }

    label nRemovedFromChi = 0;

    forAll(Z_, celli)
    {

        const scalar& Z = Z_[celli];
        const scalar& Z2 = Z2_[celli];
        const scalar& Imarker = Imarker_[celli];

        const scalar& ChiSti = ChiSt[celli];
        const scalar& rhoi = rho_[celli];
        const scalar& Vi = mesh.V()[celli];

        if
        (
            (Z_[celli] > 0.5 * stoichiometricMixtureFraction_)
            &&
            (Z_[celli] < 1.5 * stoichiometricMixtureFraction_)
            &&
            sprayCells[celli]
        )
        {
            nRemovedFromChi++;
        }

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
        )
        {

            scalar t1 = Imarker * rhoi / Beta(alpha_[celli], beta_[celli]) * pdf(alpha_[celli], beta_[celli], stoichiometricMixtureFraction_) * Vi;

            scalar denTerm = pow(max(ChiSti, 0.0), 0.5) * t1;

            den += denTerm  ;
            num += denTerm * max(ChiSti, 0.0);

        }

    }

    reduce(nRemovedFromChi, sumOp<scalar>());

    reduce(num, sumOp<scalar>());
    reduce(den, sumOp<scalar>());

    return max(minChiSt_, num/(den+VSMALL));
}

Foam::scalarField Foam::scalarDissipationRateModels::Peters::ChiZ(const Foam::scalarField& Z, const scalar& chiZst) const
{
    
    scalarField chiz(Z.size(), 0.0);

    forAll(chiz, i)
    {
        if(Z[i] > 1e-10)
        {
            chiz[i] = chiZst * fz(Z[i])/fz(stoichiometricMixtureFraction_);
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
