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

#include "unsteadyPipeInflowOutflow.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::unsteadyPipeInflowOutflow::unsteadyPipeInflowOutflow(const dictionary& dict)
:
    Cd_(readScalar(dict.lookup("Cd"))),
    d_(readScalar(dict.lookup("d"))),
    pInf_(Function1<scalar>::New("pInf", dict)),
    tInf_(Function1<scalar>::New("tInf", dict))
{
    flowArea_ = constant::mathematical::pi*sqr(d_)/4.0;
    
    
    
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::unsteadyPipeInflowOutflow::~unsteadyPipeInflowOutflow()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::unsteadyPipeInflowOutflow::flowRate(const scalar& theta, const scalar& pPipe, const scalar& tPipe, const scalar& kPipe, const scalar& RPipe)
{

    scalar mfr = 0;
    scalar mfrCoeff = 1.0;
    scalar a01 = ::sqrt(kPipe * RPipe);
    scalar phif = 0.0;
    scalar rho01 = 0.0;

    if(pPipe > pInf(theta))
    {

        Info << "pPipe > pInf_, pPipe = " << pPipe << ", pInf = " << pInf(theta) << endl;

        scalar beta = pInf(theta)/pPipe;

        scalar t1 = 2.0 /(kPipe - 1.0);
        scalar t2 = pow(beta, 2.0/kPipe);
        scalar t3 = pow(beta, (kPipe+1)/kPipe);
        a01 *= ::sqrt(tPipe);
        phif = ::sqrt(t1 * (t2 - t3));

        Info << "phif = " << phif << endl;

        mfrCoeff = -1.0;
        rho01 = pPipe/(RPipe * tPipe);
    }
    else
    {

        Info << "pPipe < pInf_, pPipe = " << pPipe << ", pInf = " << pInf(theta) << endl;

        scalar beta = pPipe/pInf(theta);
        scalar t1 = 2.0 /(kPipe - 1.0);
        scalar t2 = pow(beta, 2.0/kPipe);
        scalar t3 = pow(beta, (kPipe+1)/kPipe);
        a01 *= ::sqrt(tInf(theta));

        phif = ::sqrt(t1 * (t2 - t3));

        Info << "phif = " << phif << endl;

        rho01 = pInf(theta)/(RPipe * tInf(theta));

    }

    mfr = mfrCoeff * a01 * flowArea_ * rho01 * phif;

    return mfr;
}


// ************************************************************************* //
