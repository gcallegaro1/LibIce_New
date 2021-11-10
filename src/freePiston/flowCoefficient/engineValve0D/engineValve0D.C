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

#include "engineValve0D.H"
#include "splitCycleFunctions.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::engineValve0D::engineValve0D(const engineTime& engineDB, const dictionary& dict)
:
    engineTime_(engineDB),
    valveLift_(Function1<scalar>::New("valveLift", dict)),
    valveCd_(Function1<scalar>::New("valveCd", dict)),
    dv_(readScalar(dict.lookup("dv"))),
    nv_(readScalar(dict.lookup("nv")))

{
    //Info << "Valve lift is : " << valveLift_ << endl;
    //Info << "Valve Cd is : " << valveCd_ << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::engineValve0D::~engineValve0D()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

/*
Foam::scalar Foam::engineValve0D::adjustCrankAngle(const scalar& theta)
{

    label curCycle = theta/360.0;
    scalar curTheta = theta - curCycle * 360.0;

    return curTheta;
}
*/

Foam::scalar Foam::engineValve0D::flowRate
(
    const scalar& pCyl,
    const scalar& tCyl,
    const scalar& kCyl,
    const scalar& RCyl,
    const scalar& pPipe,
    const scalar& tPipe,
    const scalar& kPipe,
    const scalar& RPipe,
    const scalar& theta,
    const word& name
)
{





    scalar curLift = valveLift_->value(adjustCrankAngle(theta));

    scalar curCd = valveCd_->value(curLift);

    Info << "name: " << name << ", thetaAct = " <<  adjustCrankAngle(theta) << ", theta = " << theta << ", curLift = " << curLift << ", curCd = " << curCd << endl;

    scalar flowArea = curCd * constant::mathematical::pi * nv_ * sqr(dv_) / 4.0 ;

    scalar mfr = 0;
    scalar mfrCoeff = 1.0;
    scalar a01 = 0.0;
    scalar phif = 0.0;
    scalar rho01 = 0.0;

    if(pPipe > pCyl)
    {
        Info << "Valve: pPipe > pCyl" << endl;
        scalar beta = pCyl/pPipe;
        scalar t1 = 2.0 /(kPipe - 1.0);
        scalar t2 = pow(beta, 2.0/kPipe);
        scalar t3 = pow(beta, (kPipe+1)/kPipe);

        Info << "kPipe = " << kPipe << ", tPipe = " << tPipe << ", RPipe = " << RPipe << endl;

        a01 = ::sqrt(kPipe * tPipe * RPipe);
        phif = ::sqrt(t1 * (t2 - t3));
        mfrCoeff = -1.0;
        rho01 = pPipe/(RPipe * tPipe);
    }
    else
    {

        Info << "Valve: pPipe < pCyl" << endl;

        scalar beta = pPipe/pCyl;
        scalar t1 = 2.0 /(kCyl - 1.0);
        scalar t2 = pow(beta, 2.0/kCyl);
        scalar t3 = pow(beta, (kCyl+1)/kCyl);
        a01 = ::sqrt(kCyl * tCyl * RCyl);

        phif = ::sqrt(t1 * (t2 - t3));
        rho01 = pCyl/(RCyl * tCyl);

    }

    Info << "Valve: mfrCoeff = " << mfrCoeff << ", a01 = " << a01 << ", flowArea = " << flowArea << ", rho01 = " << rho01 << ", phif = " << phif << endl;
    mfr = mfrCoeff * a01 * flowArea * rho01 * phif;

    valveVel_ = mfr / (flowArea+SMALL) / rho01;


    return mfr;
}


// ************************************************************************* //
