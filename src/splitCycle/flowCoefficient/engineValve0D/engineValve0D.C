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
#include "interpolateXY.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::engineValve0D::engineValve0D(const engineTime& engineDB, const dictionary& dict)
:
    engineTime_(engineDB),
    valveLift_(Function1<scalar>::New("valveLift", dict)),
    valveCd_(Function1<scalar>::New("valveCd", dict)),
    dv_(readScalar(dict.lookup("dv"))),
    nv_(readScalar(dict.lookup("nv"))),
    CdMultiplier_(dict.lookupOrDefault("CdMul", 1.0)),
    openingCA_(readScalar(dict.lookup("openingCA"))),
    CdRevMultiplier_(dict.lookupOrDefault("CdRevMul", 1.0)),
    valveName_(dict.lookup("name")),
    casePath_(engineTime_.path()),
    valveLiftFile_(casePath_/valveName_+".lift"),
    clearance_(dict.lookupOrDefault("clearance", 0.0))
{
    
    Info << "Valve name is : " << valveName_ << endl;

    //Info << "Valve lift is : " << valveLift_ << endl;
    //Info << "Valve Cd is : " << valveCd_ << endl;
    Info << "Valve Opening Time is " << openingCA_ << " CAD" << endl;
    if(CdMultiplier_ > 0)
    {
        Info << "Flow coefficient will be scaled by " << CdMultiplier_ << endl;
    }
    if(clearance_ > 0)
    {
        Info << "Clearance is set to " << clearance_ << endl;
    }

    OFstream valveSummary(casePath_/valveName_+".phase");
    valveSummary << openingCA_ << endl;

    scalar closingCA = 0;
    bool foundClosingCA = false;

    for(label i=0; i<721; i++)
    {
        scalar theta = scalar(i);
        scalar curLift = valveLift_->value(theta);
        if(theta > 0 && curLift < SMALL && !foundClosingCA)
        {
            closingCA = theta + openingCA_;
            foundClosingCA = true;
        }
    }

    valveSummary << closingCA << endl;
    valveSummary << closingCA - openingCA_ << endl;

    OFstream valveCd(casePath_/valveName_+".Cd");
    
    for(label i = 0; i < 400; i++)
    {
        scalar hdv = 0.01 * i;
        scalar h = dv_*hdv;
        scalar curCd = valveCd_->value(hdv);
        valveCd << hdv << token::TAB << h << token::TAB << curCd << token::TAB << curCd*CdMultiplier_ << endl;
    }

    scalar thetaStart = engineTime_.timeToUserTime(engineTime_.startTime().value());
    scalar thetaEnd = engineTime_.timeToUserTime(engineTime_.endTime().value()); 
    scalar nSteps = (thetaEnd - thetaStart)/engineTime_.timeToUserTime(engineTime_.deltaTValue());

    thetaLift_.setSize(nSteps+1);
    actLift_.setSize(nSteps+1);
    
    
    forAll(thetaLift_, thetai)
    {
        thetaLift_[thetai] = thetaStart + thetai*engineTime_.timeToUserTime(engineTime_.deltaTValue());
    }
    

    for(label thetaIndex = 0 ; thetaIndex < nSteps+1; thetaIndex++)
    {
        scalar curTheta = thetaLift_[thetaIndex];
        //Info << "name = " << valveName_ << ", theta = " << curTheta << ", deltaCAD = " << closingCA - openingCA_ << endl;
        scalar thetaRel = adjustCrankAngle(curTheta);
        if(thetaRel >= openingCA_)
        {
            scalar valveTheta = max(0, thetaRel-openingCA_);
            while(valveTheta <  (closingCA - openingCA_))
            {

                actLift_[thetaIndex] = valveLift_->value(valveTheta);
                valveTheta += engineTime_.timeToUserTime(engineTime_.deltaTValue());
                thetaIndex++;
                //Info << "lift = " << valveLift_->value(valveTheta) << ", closing CA = " <<  closingCA << ", theta = " << thetaLift_[thetaIndex] << endl;
            }
        }
        else
        {
            actLift_[thetaIndex] = 0.0;    
        }
        
    } 

    /*
    forAll(thetaLift_, thetai)
    {
        Info << valveName_ << ", theta = " << thetaLift_[thetai] << ", lift = "  << actLift_[thetai] << endl;
    } 
    */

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


    //scalar curLift = valveLift_->value(adjustCrankAngle(theta)-openingCA_);
    
    scalar curLift = interpolateXY(theta, thetaLift_, actLift_) - clearance_;
    curLift = max(0.0, curLift);

    scalar curCd = CdMultiplier_ * valveCd_->value(curLift/dv_);

    Info << "name: " << name << ", thetaAct = " <<  adjustCrankAngle(theta)-openingCA_ 
        << ", theta = " << theta 
        << ", curLift = " << curLift 
        << ", L/dv = " << curLift/dv_ 
        << ", curCd = " << curCd << endl;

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

        scalar betaCr = pow(2.0 / (kPipe + 1.0), kPipe / (kPipe-1.0));
        Info << "betaCr = " << betaCr << ", kPipe = " << kPipe << endl;

        beta = max(beta, betaCr);
        Info << "beta = " << beta << endl;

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
        flowArea *= CdRevMultiplier_;
        Info << "Valve: pPipe < pCyl" << endl;


        scalar beta = pPipe/pCyl;

        scalar betaCr = pow(2.0 / (kCyl + 1.0), kCyl / (kCyl-1.0));
        Info << "betaCr = " << betaCr << ", kCyl = " << kCyl << endl;
        beta = max(beta, betaCr);
        Info << "beta = " << beta << endl;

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

    valveLiftFile_ << theta << token::TAB << curLift << token::TAB << curCd << endl;

    return mfr;

}


// ************************************************************************* //
