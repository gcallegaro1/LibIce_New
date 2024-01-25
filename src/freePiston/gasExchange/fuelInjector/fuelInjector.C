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

#include "fuelInjector.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fuelInjector::fuelInjector
(
    const engineTime& engineTime,
    const fvMesh& mesh,
    const dictionary& dict,
    const psiReactionThermo& thermo
)
:
    engineTime_(engineTime),
    mesh_(mesh),
    name_(dict.lookup("name")),
    pathFileName_(engineTime.path()),
    injectorSummary_(pathFileName_/name_+".sum"),
    mass_(readScalar(dict.lookup("injectedMass"))),
    HSOIStart_(readScalar(dict.lookup("HSOI"))),
    tStart_(-GREAT),
    timeDuration_(readScalar(dict.lookup("timeDuration"))),
    injectionSet_(false),
    fuelName_(dict.lookup("fuelName")),
    fuelTemperature_(readScalar(dict.lookup("fuelTemperature"))),
    thermo_(thermo),    

    gasProperties_( thermo_.composition().Y().size() ),
    cellZoneName_(word(dict.lookup("cellZoneName"))),
    imposeAFRatio_(Switch(dict.lookup("imposeAFRatio"))),
    targetAF_(readScalar(dict.lookup("targetAF")))

{

    fuelIndex_ = -1;
    forAll(thermo_.composition().Y(), ns)
    {
        word YiName = thermo.composition().Y()[ns].name();
        if(YiName == fuelName_)
        {
            fuelIndex_ = ns;
        }
    }

    if(fuelIndex_ < 0)
    {
        FatalErrorIn("Cannot find fuel ") << fuelName_ << " in species" << abort(FatalError);
    }

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo_.subDict(thermo_.composition().Y()[i].name())
            )
        );
    }

    hFuel_ = gasProperties_[fuelIndex_].Hs(1e5, fuelTemperature_);

    mfr_ = mass_/timeDuration_;

    scalar angleOfSector = 0;

    bool foundCyclics = false;

    forAll(mesh_.boundary(), patchi)
    {
        if(!foundCyclics && isA<cyclicFvPatch>(mesh_.boundary()[patchi]) && (mesh_.boundary()[patchi].size() > 0) )
        {
            foundCyclics = true;
            if(mesh_.boundary()[patchi].size() > 0)
            {
                vector n = mesh_.boundary()[patchi].Sf()[0];
                n /= mag(n);
                angleOfSector = 2.0 * ::acos(mag(n.y()));
            }
        }
    }

    forAll(mesh_.boundary(), patchi)
    {
        if(!foundCyclics && isA<wedgeFvPatch>(mesh_.boundary()[patchi]))
        {
            foundCyclics = true;
            if(mesh_.boundary()[patchi].size() > 0)
            {
                vector n = mesh_.boundary()[patchi].Sf()[0];
                n /= mag(n);
                angleOfSector = 2.0 * ::acos(mag(n.y()));
            }
        }
    }

    reduce(foundCyclics, orOp<bool>());

    if(!foundCyclics)
    {
        angleOfSector = constant::mathematical::pi;
    }

    reduce(angleOfSector, maxOp<scalar>());

    Info << "Computed angle of sector is = " << 180.0 * angleOfSector / constant::mathematical::pi << endl;

    nSectors_ = 2.0 * constant::mathematical::pi / angleOfSector;

    Info << "Mesh represents 1/" << nSectors_ << " of the combustion chamber" << endl;

    scalar curTime = engineTime_.startTime().value();
    label curCycle = curTime/360.;

    //scalar dtInj = engineTime.userTimeToTime(timeDuration_);

/*
    if(curTime < timeSOI)
    {
        mfrTime_.append(curTime);
        mfrVal_.append(0);
    }

    do
    {
        curTime = 360*curCycle;
        mfrTime_.append(engineTime.userTimeToTime(curCycle*360. + thetaStart_-0.01));
        mfrTime_.append(engineTime.userTimeToTime(curCycle*360. + thetaStart_));
        mfrTime_.append(engineTime.userTimeToTime(curCycle*360. + thetaStart_ + timeDuration_));
        mfrTime_.append(engineTime.userTimeToTime(curCycle*360. + thetaStart_ + timeDuration_+0.01));
        mfrVal_.append(0);
        mfrVal_.append(mfr_);
        mfrVal_.append(mfr_);
        mfrVal_.append(0);
        curCycle++;
    }while(curTime < engineTime.timeToUserTime(engineTime_.endTime().value()));

    forAll(mfrTime_, mi)
    {
        Info << "t = " << mfrTime_[mi] << ", mf = " << mfrVal_[mi] << endl;
    }
*/

}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fuelInjector::~fuelInjector()
{}

void Foam::fuelInjector::setInjection(scalar tStart)
{

    tStart_ = tStart;
    
    if(imposeAFRatio_)
    {
        scalar airMass = (fvc::domainIntegrate(thermo_.rho()*thermo_.composition().Y("air"))).value(); 
        mass_ = airMass/targetAF_;
        Info << "setting Air/fuel ratio, fuel mass = " << mass_ << endl;
        mfr_ = mass_/timeDuration_*nSectors_;
    }
    
    mfrTime_.setSize(0);
    mfrVal_.setSize(0);

    mfrTime_.append(tStart_);
    mfrTime_.append(tStart_+1e-7);
    mfrTime_.append(tStart+timeDuration_);
    mfrTime_.append(tStart+timeDuration_+1e-7);
    mfrVal_.append(0);
    mfrVal_.append(mfr_);
    mfrVal_.append(mfr_);
    mfrVal_.append(0);
     
}

void Foam::fuelInjector::update(gasExchangeSystem& gExh)
{

    Info << "Updating pipe thermodynamic conditions, cellZone = " << cellZoneName_ << endl;

    scalar deltaT = engineTime_.deltaTValue();

    label cellZoneIndex = mesh_.cellZones().findZoneID(cellZoneName_);

    if(cellZoneIndex > -1)
    {

        {

            scalar vZone = 0;

            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                vZone += mesh_.V()[celli];
            }

            scalar mfrCylSec = interpolateXY(engineTime_.value(), mfrTime_, mfrVal_)/nSectors_;

            scalar curTheta = (engineTime_.value());

            // setting source terms
            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                gExh.sMass()[celli] += mfrCylSec/vZone;
                gExh.sH()[celli] += mfrCylSec/vZone*hFuel_;
                gExh.sYi()[fuelIndex_][celli] += mfrCylSec/vZone;
                gExh.sYti()[fuelIndex_][celli] += mfrCylSec/vZone;
            }

            Info << "fuelInjector: max(sMass) = " << max(gExh.sMass()) << ", min(sMass) = " << min(gExh.sMass()) << endl;                       

        }

    }
    else
    {
        FatalErrorIn("cellZone called ") << cellZoneName_ << " not found" << abort(FatalError) << endl;
    }

}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
