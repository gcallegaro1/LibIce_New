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

#include "pdfFunctions.H"
#include "computeChiStMean.H"

namespace Foam
{

void updateAlphaAndBeta
(
    volScalarField& alpha,
    volScalarField& beta,
    const volScalarField& Z,
    const volScalarField& Z2
)
{
    forAll(Z, celli)
    {

        //scalar z2lim = min(Z2[celli], 0.5*Z[celli]*(1.0 - Z[celli]));
        scalar z2lim = min(Z2[celli], Z[celli]*(1.0 - Z[celli]));
        //scalar z2lim = min(Z2[celli], .1*Z[celli]*(1.0 - Z[celli]));

        //alpha[celli] = Beta1(Z[celli], Z2[celli]+SMALL);
        //beta[celli] = Beta2(Z[celli], Z2[celli]+SMALL);


        alpha[celli] = Beta1(Z[celli], z2lim+SMALL);
        beta[celli] = Beta2(Z[celli], z2lim+SMALL);

        scalar fMax = 1.0 / (1.0 + (beta[celli] - 1.0)/(alpha[celli] - 1.0));

//        scalar maxValue = 5000;
        scalar maxValue = 500;

        if(alpha[celli] > maxValue)
        {
            alpha[celli] = 500;
            beta[celli] = ((alpha[celli] - 1.0) - fMax * (alpha[celli] - 2.0))/fMax;
        }

        if(beta[celli] > maxValue)
        {
            beta[celli] = 500;
            alpha[celli] = (1.0 + fMax * (beta[celli] - 2.0))/(1.0 - fMax);
        }

        alpha[celli] = max(alpha[celli], SMALL);
        beta[celli] = max(beta[celli], SMALL);

    }

    //Info << "updateAlphaBeta function, finished computing alpha and beta" << endl;

    Info << "Max alpha = " << max(alpha).value() << ". min alpha = " << min(alpha).value() << endl;
    Info << "Max beta = " << max(beta).value() << ". min beta = " << min(beta).value() << endl;

}




/*
void computeChiStMean
(
    volScalarField& Xst,
    const volScalarField& Z,
    const volScalarField& Z2,
    const scalarField& alpha,
    const scalarField& beta,
    scalar stoichiometricMixtureFraction,

)
{
    scalar num = 0.0;
    scalar den = 0.0;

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

        if(Z > minZ_)
        {

        // beta1 and beta2 from Hasse Phd thesis, pp.44, formulas 4.8 and 4.9

            scalar alpha = Beta1(Z, Z2);
            scalar beta = Beta2(Z, Z2);


            scalar fMax = 1.0 / (1.0 + (beta - 1.0)/(alpha - 1.0));

            if(alpha > 500.0)
            {
                alpha = 500;
                beta = ((alpha - 1.0) - fMax * (alpha - 2.0))/fMax;
            }

            if(beta > 500.0)
            {
                beta = 500;
                alpha = (1.0 + fMax * (beta - 2.0))/(1.0 - fMax);
            }

            scalar PDF = pdf(alpha, beta, stoichiometricMixtureFraction_);


            if
            (
                Z < 4 * stoichiometricMixtureFraction_
                &&
                Z > 0.1 * stoichiometricMixtureFraction_
                &&
                PDF > VSMALL
            )
            {

                scalar t1 = Imarker * rhoi / Beta(alpha, beta) * pdf(alpha, beta, stoichiometricMixtureFraction_) * Vi;

                num += pow(max(ChiSti, 0.0), 1.5) * t1  ;
                den += pow(max(ChiSti, 0.0), 0.5) * t1  ;

            }

        }

    }

    reduce(num, sumOp<scalar>());
    reduce(den, sumOp<scalar>());

    return num/(den+VSMALL);
*/



}
