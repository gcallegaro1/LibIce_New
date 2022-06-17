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

#include "splitCycle.H"
#include "unitConversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(splitCycle, 0);
    addToRunTimeSelectionTable(engineTime, splitCycle, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::splitCycle::timeAdjustment()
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

Foam::splitCycle::splitCycle
(
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    crankConRod
    (
        name,
        rootPath,
        caseName,
        systemName,
        constantName
    ),
    rpmC_(engineDict().lookupOrDefault("rpmC", rpm())),

    conRodLengthC_(dimensionedScalar("conRodLengthC", dimLength, 0)),
    boreC_(dimensionedScalar("boreC", dimLength, 0)),
    strokeC_(dimensionedScalar("strokeC", dimLength, 0)),
    clearanceC_(dimensionedScalar("clearanceC", dimLength, 0)),
    pinOffsetC_(dimensionedScalar("pinOffsetC", dimLength, 0)),

    thetaAtMinDisplacementC_(0),

    thetaOffset_(0)
{


    // the geometric parameters are not strictly required for Time
    if (engineDict().found("conRodLengthC"))
    {
        engineDict().lookup("conRodLengthC") >> conRodLengthC_;
    }
    if (engineDict().found("boreC"))
    {
        engineDict().lookup("boreC") >> boreC_;
    }
    if (engineDict().found("strokeC"))
    {
        engineDict().lookup("strokeC") >> strokeC_;
    }
    if (engineDict().found("clearanceC"))
    {
        engineDict().lookup("clearanceC") >> clearanceC_;
    }
    if (engineDict().found("pinOffsetC"))
    {
        engineDict().lookup("pinOffsetC") >> pinOffsetC_;
    }

    if (engineDict().found("thetaOffset"))
    {
        engineDict().lookup("thetaOffset") >> thetaOffset_;
    }




    if(pinOffsetC_.value() > 0)
    {

        scalar dThetaMin = 1e-3;
        label nSteps = scalar(360)/dThetaMin;

        scalar minDisplacement = GREAT;

        for(label kk = 0; kk < nSteps; kk++)
        {

            scalar curAngle = -180 + scalar(kk) * dThetaMin;

            dimensionedScalar pistonPos = pistonPositionC(curAngle);

            if(pistonPos.value() < minDisplacement)
            {
                minDisplacement = pistonPos.value();
                thetaAtMinDisplacementC_ = curAngle;
            }
        }

        Info << "Pin Offset for Compressor is " << pinOffsetC_.value() << " m, estimated angle of minimum volume is " << thetaAtMinDisplacementC_ << " ATDC" << endl;

    }


}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //



Foam::scalar Foam::splitCycle::thetaAtMinDisplacementC() const
{
    return thetaAtMinDisplacementC_;
}

Foam::scalar Foam::splitCycle::pistonPositionC(const scalar theta) const
{

    Info << "Foam::splitCycleEngineTime::pistonPositionC" << endl;

    scalar lambda = strokeC_.value()/2.0/conRodLengthC_.value();
    scalar delta = pinOffsetC_.value()/conRodLengthC_.value();

    scalar thetaC = theta - thetaOffset_;

    Info << "lambda = " << lambda << ", delta = " << delta << ", thetaC = " << thetaC << endl;

    return
    (
        clearanceC_.value()+
        (
            strokeC_.value()/2.0
            *
            (
                (1.0 + 1.0/lambda)
                *
                ::sqrt
                (
                    1.0 - sqr
                        (
                            delta
                            /
                            (1.0 + lambda)
                        )
                )
                -
                ::cos
                (
                    degToRad(thetaC)
                )
                - (1.0 / lambda)
                *
                ::sqrt
                (
                    1.0
                    -
                    sqr
                    (
                        lambda*::sin(degToRad(thetaC))
                        -delta
                    )
                )
            )
        )
     );
}



Foam::dimensionedScalar Foam::splitCycle::pistonPositionC() const
{
    return dimensionedScalar
    (
        "pistonPosition",
        dimLength,
        pistonPositionC(theta())
    );
}


Foam::dimensionedScalar Foam::splitCycle::pistonDisplacementC() const
{
    
    //Info << "rpm = " << rpm << ", rpmC = " << rpmC << endl;

    return dimensionedScalar
    (
        "pistonDisplacement",
        dimLength,
        pistonPositionC((theta() - deltaTheta())) - pistonPositionC().value()
    );
}


Foam::dimensionedScalar Foam::splitCycle::pistonSpeedC() const
{
    return dimensionedScalar
    (
        "pistonSpeed",
        dimVelocity,
        pistonDisplacementC().value()/(deltaT().value() + VSMALL)
    );
}




// ************************************************************************* //
