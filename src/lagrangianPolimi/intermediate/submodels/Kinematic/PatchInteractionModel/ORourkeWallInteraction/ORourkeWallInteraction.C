/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

#include "ORourkeWallInteraction.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"
#include "Pstream.H"

using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
template<class CloudType>
Foam::wordList Foam::ORourkeWallInteraction<CloudType>::splashCriteriaNames_
(
    IStringStream
    (
        "(Mach Weber)"
    )()
);

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

template<class CloudType>
typename Foam::ORourkeWallInteraction<CloudType>::splashCriteria
Foam::ORourkeWallInteraction<CloudType>::splashCriteriaEnum(const word& it) const
{
    forAll(splashCriteriaNames_, i)
    {
        if (splashCriteriaNames_[i] == it)
        {
            return splashCriteria(i);
        }
    }

    FatalErrorInFunction
        << "Unknown splash criteria " << it
        << ". Valid criteria include: " << splashCriteriaNames_
        << abort(FatalError);

    return splashCriteria(0);
}


template<class CloudType>
Foam::word Foam::ORourkeWallInteraction<CloudType>::splashCriteriaStr
(
    const splashCriteria& it
) const
{
    if (it >= splashCriteriaNames_.size())
    {
        FatalErrorInFunction
            << "Unknown splash criteria enumeration" << abort(FatalError);
    }

    return splashCriteriaNames_[it];
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class CloudType>
Foam::vector Foam::ORourkeWallInteraction<CloudType>::splashDirection
(
    const vector& tanVec1,
    const vector& tanVec2,
    const vector& nf
) const
{
    // Azimuthal angle [rad]
    const scalar phiSi = twoPi*rndGen_.sample01<scalar>();

    // Ejection angle [rad]
    const scalar thetaSi = pi/180.0*(rndGen_.sample01<scalar>()*(50 - 5) + 5);

    // Direction vector of new parcel
    const scalar alpha = sin(thetaSi);
    const scalar dcorr = cos(thetaSi);
    const vector normal = alpha*(tanVec1*cos(phiSi) + tanVec2*sin(phiSi));
    vector dirVec = dcorr*nf;
    dirVec += normal;

    return dirVec/mag(dirVec);
}

template<class CloudType>
Foam::scalar Foam::ORourkeWallInteraction<CloudType>::sqrSplashMachNumber
(
    parcelType& p,
    const polyPatch& pp,
    const label facei,
    const scalar hFilm
) const
{
    const liquidProperties& liq = thermo_.liquids().properties()[0];
    const scalar pc = thermo_.thermo().p()[p.cell()];
    //const scalar sigma = liq.sigma(pc, p.T());
    const scalar mu = liq.mu(pc, p.T());

    const vector& nf = pp.faceNormals()[facei];

    const scalar Re = p.rho()*p.d()*(p.U() & nf) / mu;
    const scalar blThickness = p.d() / Foam::pow( Re , 0.5 );
    const scalar denominator = min(hFilm/p.d(),1) + blThickness/p.d();
    const scalar sqrE = weberNumber(p,pp,facei) / denominator;

    return sqrE;
}

template<class CloudType>
Foam::scalar Foam::ORourkeWallInteraction<CloudType>::weberNumber
(
    parcelType& p,
    const polyPatch& pp,
    const label facei
) const
{
    const liquidProperties& liq = thermo_.liquids().properties()[0];
    const scalar pc = thermo_.thermo().p()[p.cell()];
    const scalar sigma = liq.sigma(pc, p.T());
    const vector& nf = pp.faceNormals()[facei];

    return p.rho()*sqr(p.U()&nf)*p.d()/sigma;
}

// template<class CloudType>
// Foam::scalar Foam::ORourkeWallInteraction<CloudType>::splashMassRatio
// (
//     const scalar sqrE
// ) const
// {
//     if (sqrE > Ecrit_ && sqrE < 7500)
//     {
//         return 1.8e-4*(sqrE - Ecrit_);
//     }
//     else
//     {
//         return 0.75;
//     }
// }

// template<class CloudType>
// Foam::scalar Foam::ORourkeWallInteraction<CloudType>::splashRadiusRatio
// (
//     parcelType& p,
//     const scalar sqrE
// ) const
// {

//     // Weber number
//     const scalar We = weberNumber(p, pp, facei);

//     return max( max(Ecrit_/sqrE, 6.4/We), 0.06);
// }

// template<class CloudType>
// Foam::scalar Foam::ORourkeWallInteraction<CloudType>::wPrime
// (
//     const scalar U0
// ) const
// {
//     scalar P = rndGen_.sample01<scalar>();
//     const scalar wMax = 0.2*U0;
// }

template<class CloudType>
void Foam::ORourkeWallInteraction<CloudType>::absorbInteraction
(
    parcelType& p,
    const polyPatch& pp,
    const label facei,
    const scalar mass,
    bool& keepParticle
)
{
    if (debug)
    {
        Info<< "Parcel " << p.origId() << " absorbInteraction" << endl;
    }
    
    p.d() = Foam::pow(mass/p.nParticle()/p.rho()*6.0/pi,1.0/3);
    
    bool filmInitialization = LagrangianFilm<CloudType>::correct(p,pp,keepParticle);

}


template<class CloudType>
void Foam::ORourkeWallInteraction<CloudType>::bounceInteraction
(
    parcelType& p,
    const polyPatch& pp,
    const label facei,
    bool& keepParticle
) 
{
    if (debug)
    {
        Info<< "Parcel " << p.origId() << " bounceInteraction" << endl;
    }

    // Patch face normal
    const vector& nf = pp.faceNormals()[facei];

    // Patch velocity
    const vector& Up = this->owner().U().boundaryField()[pp.index()][facei];

    // Relative parcel velocity
    const vector Urel = p.U() - Up;

    // Flip parcel normal velocity component
    p.U() -= 2.0*nf*(Urel & nf);

    mRebound_ += p.nParticle()*p.mass();
    nParcelsRebound_++;

    keepParticle = true;
}

template<class CloudType>
void Foam::ORourkeWallInteraction<CloudType>::splashInteraction
(
    parcelType& p,
    const polyPatch& pp,
    const label facei,
    const scalar sqrE,
    const scalar hFilm,
    const scalar We,
    bool& keepParticle
)
{
    const liquidProperties& liq = thermo_.liquids().properties()[0];
    const scalar pc = thermo_.thermo().p()[p.cell()];
    const scalar sigma = liq.sigma(pc, p.T());
    const scalar mu = liq.mu(pc, p.T());

    // Patch face velocity and normal
    const fvMesh& mesh = this->owner().mesh();
    const vector& Up = this->owner().U().boundaryField()[pp.index()][facei];
    const vector& nf = pp.faceNormals()[facei];

    // Determine direction vectors tangential to patch normal
    const vector tanVec1 = normalised(perpendicular(nf));
    const vector tanVec2 = nf^tanVec1;

    // Retrieve parcel properties
    const scalar np = p.nParticle();
    const scalar m = p.mass()*np;
    const scalar d = p.d();
    const vector Urel = p.U() - Up;
    const vector Un = nf*(Urel & nf);
    const vector Ut = Urel - Un;
    const vector& posC = mesh.C()[p.cell()];
    const vector& posCf = mesh.Cf().boundaryField()[pp.index()][facei];

    const scalar mRatio = splashFraction_;

    // Total mass of (all) splashed parcels
    const scalar mSplash = m*mRatio;


    // Laplace number
    const scalar La = p.rho()*sigma*d/sqr(mu);

    // Critical Weber number
    const scalar Wec = 2630*pow(La, -0.183);

    // Number of splashed particles per incoming particle
    const scalar Ns = 5.0*(We/Wec - 1.0);

    // Average diameter of splashed particles
    const scalar dBarSplash = 1/cbrt(6.0)*cbrt(mRatio/Ns)*d + rootVSmall;

    // Cumulative diameter splash distribution
    const scalar dMax = 0.9*cbrt(mRatio)*d;
    const scalar dMin = 0.1*dMax;
    const scalar K = exp(-dMin/dBarSplash) - exp(-dMax/dBarSplash);

    // Sample splash distribution to determine secondary parcel diameters
    const scalar y = rndGen_.sample01<scalar>();
    scalar dNew = -dBarSplash*log(exp(-dMin/dBarSplash) - y*K);

    // scalar dNew = max( max(Ecrit_/sqrE, 6.4/We), 0.06);
    scalar npNew = mRatio*np*pow3(d)/pow3(dNew);

    // Surface energy of secondary parcels [J]
    scalar ESigmaSec = npNew*sigma*p.areaS(dNew);

    // Incident kinetic energy [J]
    const scalar EKIn = 0.5*m*magSqr(Un);

    // Incident surface energy [J]
    const scalar ESigmaIn = np*sigma*p.areaS(d);

     // Dissipative energy
    const scalar Ed = max(0.8*EKIn, np*Wec/12*pi*sigma*sqr(d));

    // Total energy [J]
    const scalar EKs = EKIn + ESigmaIn - ESigmaSec - Ed;

    // Switch to absorb if insufficient energy for splash
    if (EKs <= 0)
    {
        absorbInteraction(p, pp, facei, m, keepParticle);
        return;
    }
    else
    {
        mSplash_ += mSplash;
        nParcelsSplashed_++;
    }

    // Helper variables to calculate magUns0
    const scalar logD = log(d);
    const scalar coeff2 = log(dNew) - logD + rootVSmall;
    scalar coeff1 = sqr(log(dNew) - logD);

    // Magnitude of the normal velocity of the first splashed parcel
    const scalar magUns0 =
        sqrt(2.0*EKs/mSplash/(1.0 + coeff1/sqr(coeff2)));

    // Set splashed parcel properties

    const vector dirVec = splashDirection(tanVec1, tanVec2, -nf);

    // Create a new parcel by copying source parcel
    parcelType* pPtr = new parcelType(p);

    pPtr->origId() = pPtr->getNewParticleID();

    pPtr->origProc() = Pstream::myProcNo();

    if (splashParcelType_ >= 0)
    {
        pPtr->typeId() = splashParcelType_;
    }

    // Perturb new parcels towards the owner cell centre
    pPtr->track(0.5*rndGen_.sample01<scalar>()*(posC - posCf), 0);

    pPtr->nParticle() = npNew;

    pPtr->d() = dNew;

    pPtr->U() = dirVec*(mag(0.7*Ut) + magUns0*(log(dNew) - logD)/coeff2);

    // Apply correction to velocity for 2-D cases
    meshTools::constrainDirection(mesh, mesh.solutionD(), pPtr->U());

    // Add the new parcel
    this->owner().addParticle(pPtr);

    


    // Transfer remaining part of parcel to film 0 - splashMass can be -ve
    // if entraining from the film
    const scalar mDash = m - mSplash;
    if (mDash > 0)
    {
        absorbInteraction(p, pp, facei, mDash, keepParticle);
    }
    else
    {
        keepParticle = false;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeWallInteraction<CloudType>::ORourkeWallInteraction
(
    const dictionary& dict,
    CloudType& owner
)
:
    LagrangianFilm<CloudType>(dict, owner),
    rndGen_(owner.rndGen()),
    splashCriteria_
    (
        splashCriteriaEnum(this->coeffDict().lookup("splashCriteria"))
    ),
    thermo_
    (
        owner.db().objectRegistry::template lookupObject<SLGThermo>("SLGThermo")
    ),
    splashParcelType_(0),
    Ecrit_(3300.0),
    WeRebound_(0.0),
    nParcelsSplashed_(0),
    mSplash_(0),
    nParcelsRebound_(0),
    mRebound_(0),
    splashFraction_(0.0)
{
    splashParcelType_ =
        this->coeffDict().template lookupOrDefault("splashParcelType", -1);
    splashFraction_ = this->coeffDict().template lookupOrDefault("splashFraction",0.75);
    WeRebound_ = this->coeffDict().template lookupOrDefault("WeRebound",5);
    if (splashCriteria_ == itMach)
    {
        splashThreshold_ = this->coeffDict().template lookupOrDefault("splashThreshold",3300);
        Ecrit_ = splashThreshold_;
    }
    else
    {
        splashThreshold_ = this->coeffDict().template lookupOrDefault("splashThreshold",5);
    }
}

template<class CloudType>
Foam::ORourkeWallInteraction<CloudType>::ORourkeWallInteraction(const ORourkeWallInteraction<CloudType>& pim
)
:
    LagrangianFilm<CloudType>(pim),
    rndGen_(pim.rndGen_),
    splashCriteria_(pim.splashCriteria_),
    thermo_(pim.thermo_),
    Ecrit_(pim.Ecrit_),
    WeRebound_(pim.WeRebound_),
    splashParcelType_(pim.splashParcelType_),
    nParcelsSplashed_(pim.nParcelsSplashed_),
    mSplash_(pim.mSplash_),
    nParcelsRebound_(pim.nParcelsRebound_),
    mRebound_(pim.mRebound_),
    splashFraction_(pim.splashFraction_),
    splashThreshold_(pim.splashThreshold_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeWallInteraction<CloudType>::~ORourkeWallInteraction()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


template<class CloudType>
bool Foam::ORourkeWallInteraction<CloudType>::correct
(
    parcelType& p,
    const polyPatch& pp,
    bool& keepParticle
)
{
    if (isA<wallPolyPatch>(pp))
    {
        if (p.film())
        {
            bool boolToReturn = LagrangianFilm<CloudType>::correct(p,pp,keepParticle);
            return boolToReturn;
        }    
        else
        {
            const label patchi = pp.index();
            const label facei = pp.whichFace(p.face());

            //bool dummy = true;

            scalar hFilm = LagrangianFilm<CloudType>::filmHeight().boundaryFieldRef()[patchi][facei];
            scalar splashParameter = 0;
            scalar sqrE = sqrSplashMachNumber(p, pp, facei,hFilm);
            // Weber number
            const scalar We = weberNumber(p, pp, facei);
            switch (splashCriteria_)
            {
                case itMach:
                {
                    splashParameter = sqrE;
                    break;
                }
                case itWeber:
                {
                    splashParameter = We;
                    break;
                }
            }
            if(We < WeRebound_)
            {
                bounceInteraction(p, pp, facei,keepParticle);
            }
            else if (splashParameter > splashThreshold_)
            {
                splashInteraction(p, pp, facei, sqrE, hFilm, We, keepParticle);
            }
            else
            {
                absorbInteraction(p, pp, facei, p.nParticle()*p.mass(), keepParticle);
            }
            return true;
        }

    }
    return false;
}

template<class CloudType>
void Foam::ORourkeWallInteraction<CloudType>::info(Ostream& os)
{

    label nSplash0 = this->template getModelProperty<label>("nParcelsSplashed");
    label nSplashTotal =
        nSplash0 + returnReduce(nParcelsSplashed_, sumOp<label>());

    scalar msp0 = this->template getBaseProperty<scalar>("massSplash");
    scalar msp = msp0 + returnReduce(mSplash_, sumOp<scalar>());

    label nRebound0 = this->template getModelProperty<label>("nParcelsRebound");
    label nReboundTotal =
        nRebound0 + returnReduce(nParcelsRebound_, sumOp<label>());

    scalar mr0 = this->template getBaseProperty<scalar>("massRebound");
    scalar mr = mr0 + returnReduce(mRebound_, sumOp<scalar>());

    os  << "    Parcel fate (number, mass)" << nl
        << "      - Splash parcels              = " << nSplashTotal << ", " << msp << nl
        << "      - Rebound parcels             = " << nReboundTotal << ", " << mr << nl;

    if (this->writeTime())
    {
        this->setModelProperty("nParcelsSplashed", nSplashTotal);
        this->setModelProperty("massSplash", msp);
        nParcelsSplashed_ = 0;
        this->setModelProperty("nParcelsRebound", nReboundTotal);
        this->setModelProperty("massRebound", mr);
        nParcelsRebound_ = 0;
    }

    LagrangianFilm<CloudType>::info(os);
}


// ************************************************************************* //
