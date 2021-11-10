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

#include "engineTwoStrokePort0D.H"
#include "splitCycleFunctions.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::engineTwoStrokePort0D::engineTwoStrokePort0D(const freePistonLinearGenerator& engineDB, const dictionary& dict)
:
    engineTime_(engineDB),
    thetap_(readScalar(dict.lookup("thetap"))),
    Hp_(readScalar(dict.lookup("Hp"))),
    Hinit_(readScalar(dict.lookup("Hinit"))),
    Cd_(readScalar(dict.lookup("Cd"))),
    np_(readLabel(dict.lookup("np"))),
    name_(dict.lookup("name")),    
    pathFileName_(engineTime_.path()),
    flowAreaSummary_(pathFileName_/"flowArea"+name_+".sum")
       
{
    //Info << "Valve lift is : " << valveLift_ << endl;
    //Info << "Valve Cd is : " << valveCd_ << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::engineTwoStrokePort0D::~engineTwoStrokePort0D()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

/*
Foam::scalar Foam::engineTwoStrokePort0D::adjustCrankAngle(const scalar& theta)
{

    label curCycle = theta/360.0;
    scalar curTheta = theta - curCycle * 360.0;

    return curTheta;
}
*/

Foam::scalar Foam::engineTwoStrokePort0D::flowRate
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

    // find the piston position with respect to the head
    
    scalar Hpiston = engineTime_.pistonHeadDistance();
    scalar Hports = max(0, min(Hpiston - Hinit_, Hp_));

    Info << "Hpiston = " << Hpiston << ", Hports = " << Hports << endl;

    scalar flowArea = scalar(np_) * Cd_ * constant::mathematical::pi * thetap_ * engineTime_.bore().value() * Hports / 360.  ;
    
    Info << "np = " << np_ << endl;
    Info << "Cd = " << Cd_ << endl;
    Info << "thetap = " << thetap_ << endl;
    Info << "bore = " << engineTime_.bore().value() << endl;
    Info << "Hports = " << Hports << endl;
    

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

    flowAreaSummary_ << engineTime_.value() << "\t" << flowArea << "\t" << mfr << "\t" << flowArea/(constant::mathematical::pi * sqr(engineTime_.bore().value())/4.0) << endl;

    return mfr;
}


// ************************************************************************* //
