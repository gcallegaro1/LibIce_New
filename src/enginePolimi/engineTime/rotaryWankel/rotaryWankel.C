/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2018 OpenFOAM Foundation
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

#include "rotaryWankel.H"
#include "unitConversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(rotaryWankel, 0);
    addToRunTimeSelectionTable(engineTime, rotaryWankel, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::rotaryWankel::timeAdjustment()
{
    deltaT_  = degToTime(deltaT_);
    endTime_ = degToTime(endTime_);

    if
    (
        writeControl_ == writeControl::runTime
        || writeControl_ == writeControl::adjustableRunTime
    )
    {
        writeInterval_ = degToTime(writeInterval_);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rotaryWankel::rotaryWankel
(
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    engineTime
    (
        name,
        rootPath,
        caseName,
        systemName,
        constantName
    ),
    rpm_(dict_.lookup("rpm")),
    rotorRadius_(dimensionedScalar("rotorRadius", dimLength, 0)),
    eccentricity_(dimensionedScalar("eccentricity", dimLength, 0)),
    clearance_(dimensionedScalar("clearance", dimLength, 0))
{
    // geometric parameters are not strictly required for Time
    dict_.readIfPresent("rotorRadius", rotorRadius_);
    dict_.readIfPresent("eccentricity", eccentricity_);
    dict_.readIfPresent("clearance", clearance_);

    timeAdjustment();

    startTime_  = degToTime(startTime_);
    value()     = degToTime(value());

    deltaTSave_ = deltaT_;
    deltaT0_    = deltaT_;

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rotaryWankel::readDict()
{
    Time::readDict();
    timeAdjustment();
}


bool Foam::rotaryWankel::read()
{
    if (Time::read())
    {
        timeAdjustment();
        return true;
    }
    else
    {
        return false;
    }
}


Foam::scalar Foam::rotaryWankel::degToTime(const scalar theta) const
{
    // 6 * rpm => deg/s
    return theta/(6.0*rpm_.value());
}


Foam::scalar Foam::rotaryWankel::timeToDeg(const scalar t) const
{
    // 6 * rpm => deg/s
    return t*(6.0*rpm_.value());
}


Foam::scalar Foam::rotaryWankel::theta() const
{
    return timeToDeg(value());
}


Foam::word Foam::rotaryWankel::unit() const
{
    return " CAD";
}


Foam::scalar Foam::rotaryWankel::thetaRevolution() const
{
    scalar t = theta();

    while (t > 180.0)
    {
        t -= 360.0;
    }

    while (t < -180.0)
    {
        t += 360.0;
    }

    return t;
}


Foam::scalar Foam::rotaryWankel::deltaTheta() const
{
    return timeToDeg(deltaTValue());
}


Foam::scalar Foam::rotaryWankel::pistonPosition(const scalar theta) const
{

    return 0;
}

Foam::scalar Foam::rotaryWankel::piston1Position(const scalar theta) const
{
    return pistonPosition(theta);
}

Foam::scalar Foam::rotaryWankel::piston2Position(const scalar theta) const
{
    return -pistonPosition(theta);
}

Foam::scalar Foam::rotaryWankel::userTimeToTime(const scalar theta) const
{
    return degToTime(theta);
}


Foam::scalar Foam::rotaryWankel::timeToUserTime(const scalar t) const
{
    return timeToDeg(t);
}


// ************************************************************************* //
