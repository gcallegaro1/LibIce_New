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

#include "PIDController.H"
#include "splitCycleFunctions.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::PIDController::PIDController(const dictionary& dict, const word& name)
:
    PIDdict_(dict.subDict(name+"PID")),
    name_(name),
    kP_(readScalar(PIDdict_.lookup("kP"))),
    kI_(readScalar(PIDdict_.lookup("kI"))),
    kD_(readScalar(PIDdict_.lookup("kD"))),
    refValue_(readScalar(PIDdict_.lookup("refValue"))),
    intErr_(0),
    err0_(0),
    stepCounter_(0),
    active_(PIDdict_.lookup("active")),
    relative_(PIDdict_.lookup("relative")),
    setAbsoluteValue_(false),
    absoluteValue_(0.0)

{
    //Info << "Valve lift is : " << valveLift_ << endl;
    //Info << "Valve Cd is : " << valveCd_ << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PIDController::~PIDController()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

/*
Foam::scalar Foam::PIDController::adjustCrankAngle(const scalar& theta)
{

    label curCycle = theta/360.0;
    scalar curTheta = theta - curCycle * 360.0;

    return curTheta;
}
*/

void Foam::PIDController::setControlValue
(
    scalar& p,
    const scalar& controlParam
) 
{   
    if(relative_)
    {
        if(!setAbsoluteValue_)
        {
            absoluteValue_ = p;
            setAbsoluteValue_ = true;
        }
    }
    
    if(active_)
    {
        Info << "PID " << name_ << ", refValue = " << refValue_ << ", control = " << controlParam << endl;
        
        scalar err = refValue_ - controlParam;
                       
        Info << "PID " << name_ << ", err = " << err << ", delta = " << kP_ * err << endl;
        
        intErr_ += err;
        scalar dedt = err - err0_;
        
        if(stepCounter_ > 0)
        {
            Info << "PID " << name_ << ", correcting v from : " << p;
            //p = absoluteValue_ + kP_ * err + kD_ * dedt + kI_ * intErr_ ;
            p = p + kP_ * err + kD_ * dedt + kI_ * intErr_ ;
            Info << " to : " << p << endl;
        }
        
        err0_ = err;    
        stepCounter_++;
    }
}


// ************************************************************************* //
