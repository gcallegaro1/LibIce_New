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
	if(liquidCore == -0.7)
	{
		//- Put liquidCore equal to -1 to identify stripped parcel
		liquidCore = -1;
		return false;
	}

	if(Urmag < SMALL)
	{
		return false;
	}

	scalar dOld = d;

	scalar r = 0.5*d;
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

	scalar weGas = 0.5*rhoc*sqr(Urmag)*d/sigma;
	scalar weLiquid = 0.5*rho*sqr(Urmag)*d/sigma;

	// Note: Reitz is using radius instead of diameter for Re-number
	scalar reLiquid = rho*Urmag*r/mu;
	scalar ohnesorge = sqrt(weLiquid)/(reLiquid + vSmall);
	scalar taylor = ohnesorge*sqrt(weGas);

	vector acceleration = Urel/tMom;
	vector trajectory = U/mag(U);
	scalar gt = (g + acceleration) & trajectory;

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


	// KH wavelength, Eq. 4 in KH model paper referenced in header

	scalar wave_length_denom=pow((1.0+0.87*pow(weGas,1.67)),0.6);
	scalar wave_length=r*(9.02*(1.0+0.45*sqrt(ohnesorge))*(1.0+0.4*pow(taylor,0.7))/wave_length_denom);

	// KH growth rate, Eq. 5 in KH model paper referenced in header

	scalar   growth_rate=(0.34+0.38*weGas*sqrt(weGas))/((1.0+ohnesorge)*(1.0+1.4*pow(taylor,0.6)));

	scalar frequency=sqrt(sigma/(rho*r*r*r));
	growth_rate=growth_rate*frequency;

	// KH breakup time, Eq. 12 in KH model paper referenced in header

	scalar  radius_equil=b0_*wave_length;

	scalar breakup_time=3.726*b1_*r/(growth_rate*wave_length);

	scalar new_radius=(r+(dt/breakup_time)*radius_equil)/(1.0+(dt/breakup_time));

	scalar kh_model_flag=1;

	scalar length_kh=radius_equil;
	scalar time_kh=breakup_time;
	scalar  scale_ratio=length_kh/time_kh;

	//- Create a boolean variable to check if RT breakup occurs
	bool isRT = false;

	/********************   Here RT breakup routine starts   **********************/

	//- Check if RT breakup could be applied.
	//  If RTonStrippedParcels is on, RT breakup can occur also within breakup
	//  length, but only on stripped parcels.

	if(((pWalk > coreLength) || (liquidCore ==-1 && RTonStrippedParcels_)) && (weGas > weberLimit_))
	{
		// calculate drag coefficient including distortion effects

		scalar  cd = 0;

		if(reLiquid>1000.0)
		{
			  cd=0.424;
		}
		else
		{
			cd=(24.0/reLiquid)*(1.0+(1.0/6.0)*pow(reLiquid,0.6666666666667));
		}

//		cd=cd*(1.0+2.632*y);

		// calculate acceleration

		scalar  rt_accel=(3.0/8.0)*cd*rhoc*Urmag*Urmag/
				(rho*r);

		// perform bisection method search to determine the maximum growth rate and corresponding
		// wavenumber

		scalar delta_density = fabs(rho-rhoc)+1.0e-10;
		scalar k_crit=sqrt((delta_density)*rt_accel/sigma);
		scalar k_low=1.0e-10*k_crit;
		scalar k_high=(0.95*k_crit>1.0e-99)?0.95*k_crit:1.0e-99;

		scalar iter=0;
		scalar iter_max=500;

		scalar dk1=k_high*1.0e-7;
		scalar dk=(1.0<dk1)?1.0:dk1;

		scalar epsilon=1.0e-4;

		scalar converged=k_high-k_low;

		// calculate terms to go into growth rate expression

		scalar term1=(mu+muc)/(rho+rhoc);
		scalar term2=rt_accel*(delta_density)/(rho+rhoc);
		scalar term3=sigma/(rho+rhoc);
		scalar term4=(mu+muc)/(rho+rhoc);
		scalar term4_squared=term4*term4;

		// iterate until convergence

		scalar kk=1.0e-10;
		scalar kdk=0;
		scalar omega_k=0;
		scalar omega_kdk=0;
		scalar domega=0;

		while((iter<iter_max) && (converged>=epsilon))
		{
			iter=iter+1;
			kk=0.5*(k_low+k_high);

			kdk=kk+dk;
			omega_k=-kk*kk*term1+sqrt(kk*term2-kk*kk*kk*term3+kk*kk*kk*kk*term4_squared);
			omega_kdk=-kdk*kdk*term1+sqrt(kdk*term2-kdk*kdk*kdk*term3+kdk*kdk*kdk*kdk*term4_squared);

			domega=omega_kdk-omega_k;

			if(domega>0.0)
			{
				k_low=kk;
			}

			else
			{
				k_high=kk;
			}

			converged=(k_high-k_low)/kk;
		}

		// calculate maximum growth rate and corresponding wavenumber

		scalar omax=-kk*kk*term1+sqrt(kk*term2-kk*kk*kk*term3+kk*kk*kk*kk*term4_squared);
		scalar kmax=kk;

		// calculate wavelength corresponding to maximum growth rate

		scalar wave_lengthRT=cRT_*2.0*constant::mathematical::pi/kmax;

		// RT waves are growing on the drop surface if the wavelegnth is smaller than the drop diameter

		if(wave_lengthRT<2.0*r)
		{
			// calculate the breakup time and increment the time since last breakup

			scalar breakup_time=cTau_/omax;
			tcRT += dt;

			if(tcRT>breakup_time)
			{

				// Pout <<" d previous " << d << endl;
				d = wave_length;
				//  Pout <<" d after " << d << endl;
				if(reitzRT_)
				{
					scalar nDrops = d0/wave_length;
					d = cbrt(d03/nDrops);
				}

				//- Restore KH stripped mass to 0
				ms = 0.0;

				//- Restore RT distortion lifetime to 0
				//tcRT = 0.0;

				tcRT = -GREAT; //Qiyan

				//- Put tc equal to -dt to avoid KH enlargement on RT breakup parcels
				tc = -dt;

				//- Set boolean RT variable to "true" to end breakup routine
				isRT = true;

				//- Update index to 1 to indicate that first breakup the parcel has undergone is RT
				if ((KHindex == 0.0) || (KHindex == 1.0))
				{
					KHindex = 1.0;
				}
				else
				{
					//- Update index to 5 to indicate that this parcel underwent RT breakup
					KHindex = 5.0;
				}
				// Pout <<" KHindex " << KHindex << endl;
			}
		}
		else
		{
			//- Set tcRT to 0 since lambdaRT is greater than parcel diameter
			tcRT = 0.0;
		}
	}

	if(isRT)
	{
		//- Exit if RT breakup occurs
		return false;
	}

	/********************   Here KH breakup routine starts   **********************/
	if (!KHoff_)
	{

		if(KHenlarge_==1) // user can use this flag to turn off the drop enlargement code below
		{
			tc=0.0;
		}

		if(wave_length>(r/b0_))
		{
			if(tc>0.0)
			{

				// KH model drop enlargement

				if(tc<breakup_time)
				{
					tc += dt;
				}
				else
				{

					// breakup occurs

					tc=0.0;

					// calculate equilibrium radius, Eq. 10b in KH model paper referenced in header

					scalar radius_eq1=cbrt(0.75*wave_length*r*r);
					scalar radius_eq2=cbrt(1.5*constant::mathematical::pi*r*r*Urmag/growth_rate);
					scalar radius_old=r;

					// update parcel's radius (minimum of radius_eq1 and radius_eq2) and drop number
					// also zero the RT breakup time and shed_num_drop variable if breakup takes place

					r=(radius_eq1<radius_eq2)?radius_eq1:radius_eq2;


					// parcel->radius_tm1=parcel->radius; ??!?!?!?

					nParticle=nParticle*radius_old*radius_old*radius_old/(r*r*r);

					tcRT=0.0;

					scalar ndStrip=0.0;

					//- Reset stripped mass to zero
					ms = 0.0;

					d=2*r;
				}
			}
		}

		// KH model drop breakup

		else
		{

			// calculate equilibrium/child drop radius, Eq. 10a in KH model paper referenced in header

			radius_equil=b0_*wave_length;

			// calculate the updated radius, based on Eq. 11 in KH model paper referenced in header

			if(kh_model_flag==1)
			{
				scalar  new_radius=(r+(dt/breakup_time)*radius_equil)/(1.0+(dt/breakup_time));
			}
			else
			{
				new_radius=fmax(new_radius,1.0e-20);
			}

			// save parcel's drop number and calculate updated drop number

			scalar nParticleOld=nParticle;
			nParticle=nParticleOld*r*r*r/(new_radius*new_radius*new_radius);

			d=2*new_radius;


			//- Calculate the mass to be stripped
			scalar ms0 = massKH*(1.0 - pow3(d/dOld));

			//- Update stripped mass
			ms += ms0;
			scalar childMass = ms;

			//- Calculate mass for stripped droplet
			scalar mdStrip = rhopi6*pow3(2*radius_equil);

			//- Calculate number of droplets in stripped mass according to the acual value of dc
			scalar ndStrip = ms/mdStrip;

			nParticle *= pow3(dOld/d);
			//- Update index to 3 to indicate that this parcel underwent KH breakup
			KHindex = 1.5;

			//if((ms/mass0 > msLimit_) && (ndStrip >= Nd) && (ms > minimumParcelMass_))
			if((ms/mass0 > msLimit_) && (ndStrip >= Nd))
			{
				//- Update parent parcel mass
				mass -= ms;

				nParticle = mass/(rhopi6*pow3(d));

				//- Reset parent parcel stripped mass
				ms = 0.0;

				//- Reset RT distortion lifeTime
				tcRT = 0.0;

				//   vector newU = U;

				//- Update index to 4 to indicate that this parcel underwent KH breakup with stripping
				KHindex = 4.0;

				//- Create the new child parcel
				addParcel = true;

				dChild = 2*radius_equil;

				massChild = childMass;
			}
		}


		return addParcel;
	}
    
    return addParcel;

}

// ************************************************************************* //
