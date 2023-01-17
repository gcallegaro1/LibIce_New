/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

#include "eKHRT.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::eKHRT<CloudType>::eKHRT
(
		const dictionary& dict,
		CloudType& owner
)
:
BreakupModel<CloudType>(dict, owner, typeName),
b0_(0.61),
b1_(40.0),
cTau_(1.0),
cRT_(0.1),
msLimit_(0.03),
weberLimit_(6.0),
cBU_(0.0),
KHDiameterLimit_(0.0),
RTDiameterLimit_(0.0),
minimumParcelMass_(1e-15),
constBULength_(false),
KHenlarge_(false),
KHonStrippedParcels_(false),
RTonStrippedParcels_(false),
KHoff_(false),
reitzRT_(false)
{
	Info << "eKHRT model " << endl;
	if (!this->defaultCoeffs(true))
	{
		Info << " no defaultCoeffs " << endl;
		this->coeffDict().lookup("B0") >> b0_;
		this->coeffDict().lookup("B1") >> b1_;
		Info << "b1_" << b1_ << endl;
		this->coeffDict().lookup("Ctau") >> cTau_;
		this->coeffDict().lookup("CRT") >> cRT_;
		this->coeffDict().lookup("msLimit") >> msLimit_;
		this->coeffDict().lookup("WeberLimit") >> weberLimit_;
		this->coeffDict().lookup("cBU") >> cBU_;
		this->coeffDict().lookup("KHDiameterLimit") >> KHDiameterLimit_;
		this->coeffDict().lookup("RTDiameterLimit") >> RTDiameterLimit_;
		this->coeffDict().lookup("minimumParcelMass") >> minimumParcelMass_;
		// this->coeffDict().template lookup<Switch>("constantBULength") >> constBULength_;
		// Info << "constBULength_" << constBULength_ << endl;
		constBULength_ = this->coeffDict().template lookup<Switch>("constantBULength");
		//  Info << "constBULength_" << constBULength_ << endl;
		KHenlarge_ = this->coeffDict().template lookup<Switch>("KHenlarge");

		KHonStrippedParcels_ = this->coeffDict().template lookup<Switch>("KHonStrippedParcels");
		//this->coeffDict().template lookup<Switch>("KHonStrippedParcels") >> KHonStrippedParcels_;
		RTonStrippedParcels_ = this->coeffDict().template lookup<Switch>("RTonStrippedParcels");
		//this->coeffDict().template lookup<Switch>("RTonStrippedParcels") >> RTonStrippedParcels_;

		// this->coeffDict().template lookup<Switch>("KHvelocityDeviation") >> KHvelocityDeviation_;
		KHoff_ = this->coeffDict().template lookup<Switch>("KHoff");

		//  this->coeffDict().template lookup<Switch>("KHoff") >> KHoff_;

		reitzRT_ = this->coeffDict().template lookup<Switch>("reitzRT");
		//this->coeffDict().template lookup<Switch>("reitzRT") >> reitzRT_;


	}
}


template<class CloudType>
Foam::eKHRT<CloudType>::eKHRT(const eKHRT<CloudType>& bum)
:
BreakupModel<CloudType>(bum),
b0_(bum.b0_),
b1_(bum.b1_),
cTau_(bum.cTau_),
cRT_(bum.cRT_),
msLimit_(bum.msLimit_),
weberLimit_(bum.weberLimit_),
cBU_(bum.cBU_),
KHDiameterLimit_(bum.KHDiameterLimit_),
RTDiameterLimit_(bum.RTDiameterLimit_),
constBULength_(bum.constBULength_),
KHenlarge_(bum.KHenlarge_),
KHonStrippedParcels_(bum.KHonStrippedParcels_),
RTonStrippedParcels_(bum.RTonStrippedParcels_),
KHoff_(bum.KHoff_),
reitzRT_(bum.reitzRT_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::eKHRT<CloudType>::~eKHRT()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
bool Foam::eKHRT<CloudType>::update
(
		const scalar dt,
		const vector& g,
		scalar& d,
		scalar& liquidCore,
		scalar& tc,
		scalar& tcRT,
		scalar& ms,
		scalar& nParticle,
		scalar& KHindex,
		scalar& y,
		scalar& yDot,
		const scalar d0,
		const scalar rho,
		const scalar mu,
		const scalar sigma,
		const vector& U,
		const scalar rhoc, // Gas density in the cell
		const scalar muc, // Gas dynamic viscosity in the cell
		const vector& Urel,
		const scalar Urmag,
		const scalar tMom,
		scalar& dChild,
		scalar& massChild,
		const vector& pos,
		const vector& injectionPos,
		const scalar& injectorDiameter,
		const scalar pAmbient,
		Random& rndGen,
		const scalar rhoAmbient, // Average gas density
		const scalar muAmbient // Average gas dynamic viscosity
)
{
	//  Pout << "constBULength_" << constBULength_ << endl;

	//  Pout << "KHoff_" << KHoff_ << endl;

	bool addParcel = false;

	//- This check avoids to execute the breakup routine on a parcel which has been created in the current timestep
//	if(liquidCore == -0.7)
//	{
//		//- Put liquidCore equal to -1 to identify stripped parcel
//		liquidCore = -1;
//		return false;
//	}
//
//
//	if(Urmag < SMALL)
//	{
//		return false;
//	}

	scalar dOld = d;

	//scalar r = 0.5*d;
	//scalar r0 = 0.5*d0;
	scalar d3 = pow3(d);
	scalar d03 = pow3(d0);

	//- Multiplying factor
	scalar rhopi6 = rho*constant::mathematical::pi/6.0;

	//- Mass of the parcel
	scalar mass = nParticle*d3*rhopi6;

	//- Initial mass of the parcel
	scalar mass0 = nParticle*d03*rhopi6;

	//- Unstripped mass of the parcel
	//scalar massKH0 = mass0 - ms;

	//- Unstripped mass of the parcel
	scalar massKH = mass - ms;

	//- Number of droplets in the unstripped part of the parcel
	//scalar Nd0 = massKH/(rhopi6*d03);

	//- Number of droplets in the unstripped part of the parcel
	scalar Nd = massKH/(rhopi6*d3);

	scalar weGas = 0.5*rhoAmbient*sqr(Urmag)*d/sigma;
	scalar weLiquid = 0.5*rho*sqr(Urmag)*d/sigma;

	// Note: Reitz is using radius instead of diameter for Re-number
	scalar reLiquid = 0.5*rho*Urmag*d/mu;
	scalar ohnesorge = sqrt(weLiquid)/(reLiquid + vSmall);
	scalar taylor = ohnesorge*sqrt(weGas);

	//reGas needed for RT breakup
	scalar reRT = 1e-10+rhoAmbient*Urmag*d/muAmbient;
	scalar weRT = 0.5*rhoAmbient*sqr(Urmag)*d/sigma;


	vector acceleration = Urel/tMom;
//	vector trajectory = U/mag(U);
//	scalar gt = (g + acceleration) & trajectory;

	//- Distance of the parcel from the injector()
	scalar pWalk = mag(pos - injectionPos);

	//- Breakup length: G. Stiesch, Modeling Engine Spray and
	//  Combustion Processes, Springer, 2003 - page 161, relation (5.109)
	scalar coreLength = 0.0;

	if(constBULength_)
	{
		coreLength = cBU_*injectorDiameter*sqrt(rho/rhoAmbient);
		// Pout << "coreLength = " << coreLength << endl;
	}


	//- Check if RT breakup could be applied.
	//  If RTonStrippedParcels is on, RT breakup can occur also within breakup
	//  length, but only on stripped parcels.

	//- Create a boolean variable to check if RT breakup occurs
	bool isRT = false;
	const scalar averageParcelMass = this->owner().averageParcelMass();


	if((pWalk > coreLength) && (Urmag!=0) && (d>0)&& (weGas > weberLimit_))
	{
		#include "eRT.H"

	}

	if(liquidCore == -0.7)
	{
		#include "eRT.H"
	}

	if (!isRT)
	{
		#include "eKH.H"
	}


		if (d<1e-8)
		{
			d=1e-8;
			nParticle *= pow3(dOld/d);
		}

		return addParcel;

}

// ************************************************************************* //
