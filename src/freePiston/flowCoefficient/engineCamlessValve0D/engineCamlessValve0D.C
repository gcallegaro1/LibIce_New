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

#include "engineCamlessValve0D.H"
#include "splitCycleFunctions.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::engineCamlessValve0D::engineCamlessValve0D(const freePistonLinearGenerator& engineDB, const dictionary& dict)
:
    engineTime_(engineDB),
    //valveLift_(Function1<scalar>::New("valveLift", dict)),
    valveCd_(Function1<scalar>::New("valveCd", dict)),
    dv_(readScalar(dict.lookup("dv"))),
    nv_(readScalar(dict.lookup("nv"))),
    delta_(readScalar(dict.lookup("delta"))),
    HPistonOpen_(readScalar(dict.lookup("HPistonOpen"))),
    tInit_(readScalar(dict.lookup("tInit"))),
    Ta_(readScalar(dict.lookup("Ta"))),    
    tauOn_(readScalar(dict.lookup("tauOn"))),    
    tauOff_(readScalar(dict.lookup("tauOff"))),    
    
    odeSolver_( ODESolver::New(*this, dict)),
    hInit_(readScalar(dict.lookup("hInit"))), 
    hServoValve_(0.0),
    hValve_(hInit_),
    valveVelocity_(0.0),
    valveP_(1e5),

    sHOff_(readScalar(dict.lookup("sHOff"))),
    sHOn_(readScalar(dict.lookup("sHOn"))),
    sLOff_(readScalar(dict.lookup("sLOff"))),
    sLOn_(readScalar(dict.lookup("sLOn"))),
    A0h_(readScalar(dict.lookup("A0h"))),
    A0l_(readScalar(dict.lookup("A0l"))),
    Ph_(readScalar(dict.lookup("Ph"))),
    Pl_(readScalar(dict.lookup("Pl"))),
    rho_(readScalar(dict.lookup("rho"))),
    Ap_(readScalar(dict.lookup("Ap"))),
    K_(readScalar(dict.lookup("K"))),
    C_(readScalar(dict.lookup("C"))),
    Fpreload_(readScalar(dict.lookup("Fpreload"))),
    m_(readScalar(dict.lookup("m"))),
    Vpd_(readScalar(dict.lookup("Vpd"))),
    Eb_(readScalar(dict.lookup("Eb"))),
    CdL_(readScalar(dict.lookup("CdL"))), 
    CdH_(readScalar(dict.lookup("CdH"))),
   
    actuating_(true), // actuating_(false)
    isClosed_(true),   // aggiunto questo 

    name_(dict.lookup("name")),
    pathFileName_(engineTime_.path()),
    valveSummary_(pathFileName_/name_+".sum"),
    flowAreaSummary_(pathFileName_/"flowArea"+name_+".sum")

{
    
    //if(hServoValve_ > SMALL)
    //{
    //    isClosed_ = false;
    //}
    
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::engineCamlessValve0D::~engineCamlessValve0D()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

/*
Foam::scalar Foam::engineCamlessValve0D::adjustCrankAngle(const scalar& theta)
{

    label curCycle = theta/360.0;
    scalar curTheta = theta - curCycle * 360.0;

    return curTheta;
}
*/

Foam::scalar Foam::engineCamlessValve0D::flowRate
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


    // calculate valve lift


    scalar curLift = hValve_; //valveLift_->value(adjustCrankAngle(theta));

    scalar curCd = valveCd_->value(curLift/dv_);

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

    flowAreaSummary_ 
    << engineTime_.value() << "\t"  // 1
    << curLift << "\t"  // 2
    << curCd << "\t"    // 3
    << flowArea << "\t" // 4
    << mfr      << "\t"        // 5
    << flowArea/(constant::mathematical::pi * sqr(engineTime_.bore().value())/4.0) << "\t" // 6
    << curLift/dv_ // 7
    << endl;

    return mfr;
}


// ************************************************************************* //
