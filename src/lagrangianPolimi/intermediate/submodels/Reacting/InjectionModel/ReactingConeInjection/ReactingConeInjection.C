/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify itref_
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

#include "ReactingConeInjection.H"
#include "TimeFunction1.H"
#include "Constant.H"
#include "mathematicalConstants.H"
#include "unitConversion.H"
#include "phaseProperties.H"
#include "Table.H"
#include "linearInterpolationWeights.H"
#include "liquidMixtureProperties.H"

using namespace Foam::constant::mathematical;

// * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::setInjectionMethod()
{
    const word injectionMethod =
        this->coeffDict().template lookupOrDefault<word>
        (
            "injectionMethod",
            word::null
        );

    if (injectionMethod == "point" || injectionMethod == word::null)
    {
        injectionMethod_ = imPoint;

        updateMesh();
    }
    else if (injectionMethod == "disc")
    {
        injectionMethod_ = imDisc;

        this->coeffDict().lookup("dInner") >> dInner_;
        this->coeffDict().lookup("dOuter") >> dOuter_;
    }
    else
    {
        FatalErrorInFunction
            << "injectionMethod must be either 'point' or 'disc'"
            << exit(FatalError);
    }
}


template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::setFlowType()
{
    const word flowType =
        this->coeffDict().template lookupOrDefault<word>
        (
            "flowType",
            word::null
        );

    if (flowType == "constantVelocity" || flowType == word::null)
    {
        flowType_ = ftConstantVelocity;

        Umag_.reset(this->coeffDict());
    }
    else if (flowType == "pressureDrivenVelocity")
    {
        flowType_ = ftPressureDrivenVelocity;

        Pinj_.reset(this->coeffDict());
    }
    else if (flowType == "flowRateAndDischarge")
    {
        flowType_ = ftFlowRateAndDischarge;

        this->coeffDict().lookup("dInner") >> dInner_;
        this->coeffDict().lookup("dOuter") >> dOuter_;

        Cd_.reset(this->coeffDict());
    }
    else
    {
        FatalErrorInFunction
            << "flowType must be either 'constantVelocity', "
            << "'pressureDrivenVelocity' or 'flowRateAndDischarge'"
            << exit(FatalError);
    }
}

template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::setConeAngleMethod()
{
    const word coneAngle =
        this->coeffDict().template lookupOrDefault<word>
        (
            "coneAngle",
            word::null
        );

    if (coneAngle == "constant" || coneAngle == word::null)
    {
        coneAngle_ = constant;
    }
    else if (coneAngle == "blob")
    {
        coneAngle_ = blob;

        this->coeffDict().lookup("LDRatio") >> LDRatio_;

        constantFt_ = Switch(this->coeffDict().lookup("constantFt"));
     /*   scalar A = 3.0 + LDRatio_*0.28;
        scalar ftGam = 0;
        scalar ft = sqrt(3.0)/6.0;

        if(!constantFt_)
        {
            FatalErrorInFunction
            << "only 'constantFt' is available"
            << exit(FatalError);
        }
        scalar tanAlphaHalf = 4.0*constant::mathematical::pi / A * sqrt(rhoAmbient/rhoFuel) * ft;
        thetaOuter_.reset(180.0 * atan(tanAlphaHalf) / constant::mathematical::pi;);*/

    }
    else
    {
        FatalErrorInFunction
            << "coneAngle must be either 'constant' or 'blob'"
            << exit(FatalError);
    }
}
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ReactingConeInjection<CloudType>::ReactingConeInjection
(
    const dictionary& dict,
    CloudType& owner,
    const word& modelName
)
:
    InjectionModel<CloudType>(dict, owner, modelName, typeName),
    injectionMethod_(imPoint),
    flowType_(ftConstantVelocity),
    coneAngle_(constant),
    position_
    (
        TimeFunction1<vector>
        (
            owner.db().time(),
            "position",
            this->coeffDict()
        )
    ),
    positionIsConstant_(isA<Function1s::Constant<vector>>(position_)),
    direction_
    (
        TimeFunction1<vector>
        (
            owner.db().time(),
            "direction",
            this->coeffDict()
        )
    ),
    injectorCell_(-1),
    injectorTetFace_(-1),
    injectorTetPt_(-1),
    duration_(this->coeffDict().template lookup<scalar>("duration")),
    parcelsPerSecond_
    (
        this->coeffDict().template lookup<scalar>("parcelsPerSecond")
    ),

    flowRateProfile_
    (
        TimeFunction1<scalar>
        (
            owner.db().time(),
            "flowRateProfile",
            this->coeffDict()
        )
    ),

    thetaInner_
    (
        TimeFunction1<scalar>
        (
            owner.db().time(),
            "thetaInner",
            this->coeffDict()
        )
    ),
    thetaOuter_
    (
        TimeFunction1<scalar>
        (
            owner.db().time(),
            "thetaOuter",
            this->coeffDict()
        )
    ),
    sizeDistribution_
    (
        distributionModel::New
        (
            this->coeffDict().subDict("sizeDistribution"), owner.rndGen()
        )
    ),
    dInner_(vGreat),
    dOuter_(vGreat),
    LDRatio_(vGreat),
    constantFt_(true),
    Umag_(owner.db().time(), "Umag"),
    Cd_(owner.db().time(), "Cd"),
    Pinj_(owner.db().time(), "Pinj"),
    curVelocity_(0),
    penetrationCorrectionForGasDensity_(false),
    penetrationCorrectionfactor_(1.0),
    correctInjectedMassWithLHV_(this->coeffDict().lookupOrDefault("correctInjectedMassWithLHV", false)),
    refLHV_(this->coeffDict().lookupOrDefault("refLHV", 1.0)),
    curLHV_(this->coeffDict().lookupOrDefault("curLHV", 1.0)),
    Y_(this->coeffDict().lookup("Y")),
    T_(readScalar(this->coeffDict().lookup("T")))
{

    if(this->coeffDict().found("penetrationCorrectionForGasDensity"))
    {
        penetrationCorrectionForGasDensity_ = Switch(this->coeffDict().lookup("penetrationCorrectionForGasDensity"));
    }

    if(penetrationCorrectionForGasDensity_)
    {
        penetrationCorrectionfactor_ = readScalar(this->coeffDict().lookup("penetrationCorrectionfactor"));
    }

    Info << "Duration PRE = " << duration_ << endl;

    //duration_ = owner.db().time().userTimeToTime(duration_);

    Info << "Duration POST = " << duration_ << endl;

    setInjectionMethod();

    setFlowType();

    setConeAngleMethod();

    //Info << "flow rate profile" << flowRateProfile_ << endl;

    // Set total volume to inject
    this->volumeTotal_ = flowRateProfile_.integrate(0, owner.db().time().timeToUserTime(duration_));

    Info << "Volume total = " << this->volumeTotal_ << endl;

    if(correctInjectedMassWithLHV_)
    {
        Info << "Injected fuel mass will be scaled by " <<  refLHV_/curLHV_   << endl;
        Info << "Flow coefficient will be scaled by : " << refLHV_/curLHV_ << " , to account for the mass variation" << endl;

    }
    else
    {
        refLHV_= 1.0;
        curLHV_ = 1.0;
    }

    updateMesh();


}


template<class CloudType>
Foam::ReactingConeInjection<CloudType>::ReactingConeInjection
(
    const ReactingConeInjection<CloudType>& im
)
:
    InjectionModel<CloudType>(im),
    injectionMethod_(im.injectionMethod_),
    flowType_(im.flowType_),
    coneAngle_(im.coneAngle_),
    position_(im.position_),
    positionIsConstant_(im.positionIsConstant_),
    direction_(im.direction_),
    injectorCell_(im.injectorCell_),
    injectorTetFace_(im.injectorTetFace_),
    injectorTetPt_(im.injectorTetPt_),
    duration_(im.duration_),
    parcelsPerSecond_(im.parcelsPerSecond_),
    flowRateProfile_(im.flowRateProfile_),
    thetaInner_(im.thetaInner_),
    thetaOuter_(im.thetaOuter_),
    sizeDistribution_(im.sizeDistribution_().clone().ptr()),
    dInner_(im.dInner_),
    dOuter_(im.dOuter_),
    LDRatio_(im.LDRatio_),
    constantFt_(im.constantFt_),
    Umag_(im.Umag_),
    Cd_(im.Cd_),
    Pinj_(im.Pinj_),
    curVelocity_(im.curVelocity_),
    Y_(im.Y_),
    T_(im.T_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ReactingConeInjection<CloudType>::~ReactingConeInjection()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::updateMesh()
{
    if (injectionMethod_ == imPoint && positionIsConstant_)
    {
        vector position = position_.value(0);
        this->findCellAtPosition
        (
            injectorCell_,
            injectorTetFace_,
            injectorTetPt_,
            position
        );
    }
}


template<class CloudType>
Foam::scalar Foam::ReactingConeInjection<CloudType>::timeEnd() const
{
    return this->SOI_ + duration_;
}


template<class CloudType>
Foam::label Foam::ReactingConeInjection<CloudType>::parcelsToInject
(
    const scalar time0,
    const scalar time1
)
{
    if (time0 >= 0 && time0 < duration_)
    {
        //// Standard calculation
        return floor(parcelsPerSecond_*(time1 - time0));

        // Modified calculation to make numbers exact
        //return floor(parcelsPerSecond_*time1 - this->parcelsAddedTotal());
    }
    else
    {
        return 0;
    }
}


template<class CloudType>
Foam::scalar Foam::ReactingConeInjection<CloudType>::volumeToInject
(
    const scalar time0,
    const scalar time1
)
{

    //Pout << "volume to inject, t0 = " << time0 << ", t1 = " << time1 << endl;

    if (time0 >= 0 && time0 < duration_)
    {
        //return flowRateProfile_.integrate(time0, time1);
        return flowRateProfile_.integrate(this->owner().db().time().timeToUserTime(time0), this->owner().db().time().timeToUserTime(time1));
    }
    else
    {
        return 0;
    }
}

template<class CloudType>
Foam::scalar Foam::ReactingConeInjection<CloudType>::thetaOuter
(
    const scalar t,
   // const scalar Umag,
    const scalar rhoFuel,
    const scalar rhoAmbient
) const
{
    scalar thetaOuter = thetaOuter_.value(t);
    switch (coneAngle_)
    {
        case constant:
        {
            thetaOuter = thetaOuter_.value(t);
           // Pout << "thetaOuter" << thetaOuter <<endl;

            break;
        }
        case blob:
        {
          //  scalar rhoFuel = parcel.rho();
           // scalar rhoAmbient = this->owner().rhoAmbient();
           // scalar sigma = parcel.sigma();
           // scalar muLiquid = parcel.mu();
           // scalar weberLiquid = rhoFuel * sqr(Umag) * dOuter_ / sigma;
            //scalar reynoldsLiquid = rhoFuel * (Umag) * dOuter_ / muLiquid;
            scalar A = 3.0 + LDRatio_*0.28;
            //scalar ftGam = 0;
            scalar ft = sqrt(3.0)/6.0;

            if(!constantFt_)
            {
                FatalErrorInFunction
                << "only 'constantFt' is available"
                << exit(FatalError);
                /*if (weberLiquid > SMALL && reynoldsLiquid > SMALL)
                {
                    ftGam = sqr(reynoldsLiquid/weberLiquid)*(rhoFuel/rhoAmbient);
                    ft = sqrt(3.0)/6.0*(1-exp(-10.0*ftGam));
                }
                else
                {
                    ft = sqrt(3.0)/6.0;
                }*/
            }

            scalar tanAlphaHalf = 4.0*constant::mathematical::pi / A * sqrt(rhoAmbient/rhoFuel) * ft;
            thetaOuter = 180.0 * atan(tanAlphaHalf) / constant::mathematical::pi;
        }
    }
  //  Pout << "thetaOuter" << thetaOuter <<endl;
    return thetaOuter;
}
template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::setPositionAndCell
(
    const label parcelI,
    const label,
    const scalar time,
    vector& position,
    label& cellOwner,
    label& tetFacei,
    label& tetPti
)
{
    Random& rndGen = this->owner().rndGen();

    const scalar t = time - this->SOI_;

    switch (injectionMethod_)
    {
        case imPoint:
        {
            position = position_.value(t);
            if (positionIsConstant_)
            {
                cellOwner = injectorCell_;
                tetFacei = injectorTetFace_;
                tetPti = injectorTetPt_;
            }
            else
            {
                this->findCellAtPosition
                (
                    cellOwner,
                    tetFacei,
                    tetPti,
                    position,
                    false
                );
            }
            break;
        }
        case imDisc:
        {
            const scalar beta = twoPi*rndGen.globalScalar01();
            const scalar frac = rndGen.globalScalar01();
            const vector n = normalised(direction_.value(t));
            const vector t1 = normalised(perpendicular(n));
            const vector t2 = normalised(n ^ t1);
            const vector tanVec = t1*cos(beta) + t2*sin(beta);
            const scalar d = sqrt((1 - frac)*sqr(dInner_) + frac*sqr(dOuter_));
            position = position_.value(t) + d/2*tanVec;
            this->findCellAtPosition
            (
                cellOwner,
                tetFacei,
                tetPti,
                position,
                false
            );
            break;
        }
        default:
        {
            break;
        }
    }
}


template<class CloudType>
void Foam::ReactingConeInjection<CloudType>::setProperties
(
    const label parcelI,
    const label,
    const scalar time,
    typename CloudType::parcelType& parcel
)
{
   
    curVelocity_ = 0;

    Random& rndGen = this->owner().rndGen();

    const scalar t = time - this->SOI_;

    //Pout << "Foam::ReactingConeInjection<CloudType>::setProperties, t = " << t << ", time = " << time << ", SOI = " << this->SOI_ << endl;

    // Get the angle from the axis and the vector perpendicular from the axis.
    // If injecting at a point, then these are calculated from two new random
    // numbers. If a disc, then these calculations have already been done in
    // setPositionAndCell, so the angle and vector can be reverse engineered
    // from the position.

    scalar theta = vGreat;
    vector tanVec = vector::max;
    switch (injectionMethod_)
    {
        case imPoint:
        {
            const scalar beta = twoPi*rndGen.scalar01();
            const scalar frac = rndGen.scalar01();
            const vector n = normalised(direction_.value(t));
            const vector t1 = normalised(perpendicular(n));
            const vector t2 = normalised(n ^ t1);
            tanVec = t1*cos(beta) + t2*sin(beta);
            theta =
                degToRad
                (
                    sqrt
                    (
                        (1 - frac)*sqr(thetaInner_.value(t))
                        + frac*sqr(thetaOuter(t, parcel.rho(), this->owner().rhoAmbient()))
                    )
                );
            break;
        }
        case imDisc:
        {
            const scalar r = mag(parcel.position() - position_.value(t));
            const scalar frac = (2*r - dInner_)/(dOuter_ - dInner_);
            tanVec = normalised(parcel.position() - position_.value(t));
            theta =
                degToRad
                (
                    (1 - frac)*thetaInner_.value(t)
                    + frac*thetaOuter(t, parcel.rho(), this->owner().rhoAmbient())
                );
          //  Pout << "thetaOuter(t, parcel.rho(), this->owner().rhoAmbient()) " << thetaOuter(t, parcel.rho(), this->owner().rhoAmbient()) <<endl;
          //  Pout << "theta " << theta <<endl;
            break;

        }
        default:
        {
            break;
        }
    }

    // The direction of injection
    const vector dirVec =
        normalised
        (
            cos(theta)*normalised(direction_.value(t))
          + sin(theta)*tanVec
        );

    // Set the velocity
    switch (flowType_)
    {
        case ftConstantVelocity:
        {
            parcel.U() = Umag_.value(t)*dirVec;
            curVelocity_ = mag(parcel.U());
            break;
        }
        case ftPressureDrivenVelocity:
        {
            const scalar pAmbient = this->owner().pAmbient();
            const scalar rho = parcel.rho();
            const scalar Umag = ::sqrt(2*(Pinj_.value(t) - pAmbient)/rho);
            parcel.U() = Umag*dirVec;
            curVelocity_ = mag(parcel.U());
            break;
        }
        case ftFlowRateAndDischarge:
        {
            const scalar A = 0.25*pi*(sqr(dOuter_) - sqr(dInner_));
            const scalar massFlowRate =
                 this->massTotal()*flowRateProfile_.value(this->owner().db().time().timeToUserTime(t))/this->volumeTotal();
            const scalar Umag =
                massFlowRate/(parcel.rho()*Cd_.value(t)*A);
            parcel.U() = Umag*dirVec;
            curVelocity_ = mag(parcel.U());

            //Pout << "massTotal = " << this->massTotal() << endl;
            //Pout << "t = " << t << ", flowRateProfile = " << flowRateProfile_.value(this->owner().db().time().timeToUserTime(t)) << ", t = " << t << ", t val = " << this->owner().db().time().timeToUserTime(t) << endl;
            //Pout << "mfr = " << flowRateProfile_ << endl;
            //Pout << "volumeTotal = " << this->volumeTotal() << endl;
            //Pout << "Umag = " << Umag << ", Umag*dirVec = " << Umag*dirVec << ", position = " << parcel.position()  << endl;
            //Pout << "rho = " << parcel.rho() << endl;

            break;
        }
        default:
        {
            break;
        }
    }

    // Correct the velocity
    if (!penetrationCorrectionForGasDensity_)
    {
        // do nothing
    }
    else
    {
        const scalar rhoAmbient = this->owner().rhoAmbient();

        parcel.U() *= penetrationCorrectionfactor_ * pow(rhoAmbient/1.292, -0.22);
        curVelocity_ = mag(parcel.U());
    }


    //Pout << "CurVelocity = " << curVelocity_ << endl;
    // Set the particle diameter
    parcel.d() = sizeDistribution_->sample();

    parcel.T() = T();
    parcel.Y() = Y();

    //typedef typename CloudType::reactingCloudType reactingCloudType;

    //const liquidMixtureProperties& lmp = this->owner().thermo().liquids();    
    //Pout << "post rho = " << parcel.rho() << endl;
    

}

template<class CloudType>
Foam::scalar Foam::ReactingConeInjection<CloudType>::velocity(scalar time) const
{
    reduce(curVelocity_, maxOp<scalar>());
    return curVelocity_;
}

template<class CloudType>
bool Foam::ReactingConeInjection<CloudType>::fullyDescribed() const
{
    return false;
}


template<class CloudType>
bool Foam::ReactingConeInjection<CloudType>::validInjection(const label)
{
    return true;
}


// ************************************************************************* //
