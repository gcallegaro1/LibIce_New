

// KH wavelength, Eq. 4 in KH model paper referenced in header

scalar wave_length_denom=pow((1.0+0.87*pow(weGas,1.67)),0.6);
scalar wave_length=d*0.5*(9.02*(1.0+0.45*sqrt(ohnesorge))*(1.0+0.4*pow(taylor,0.7))/wave_length_denom);

// KH growth rate, Eq. 5 in KH model paper referenced in header

scalar   growth_rate=(0.34+0.38*weGas*sqrt(weGas))/((1.0+ohnesorge)*(1.0+1.4*pow(taylor,0.6)));

scalar frequency=sqrt(sigma/(rho*d*0.5*d*0.5*d*0.5));
growth_rate=growth_rate*frequency;

// KH breakup time, Eq. 12 in KH model paper referenced in header

scalar  radius_equil=b0_*wave_length;

scalar breakup_timeKH=3.726*b1_*d*0.5/(growth_rate*wave_length);

scalar new_radius=(d*0.5+(dt/breakup_timeKH)*radius_equil)/(1.0+(dt/breakup_timeKH));

scalar kh_model_flag=1;

scalar length_kh=radius_equil;
scalar time_kh=breakup_timeKH;
scalar  scale_ratio=length_kh/time_kh;



if(!KHenlarge_) // user can use this flag to turn off the drop enlargement code below
{
	tc=0.0;
}

if(wave_length>=(d*0.5/b0_))
{
	if(tc>0.0)

	{
		// KH model drop enlargement



		if(tc<breakup_timeKH)
		{
			tc += dt;
		}
		else
		{
			// breakup occurs

			tc=0;

			// calculate equilibrium radius, Eq. 10b in KH model paper referenced in header

			scalar radius_eq1=cbrt(0.75*wave_length*d*0.5*d*0.5);
			scalar radius_eq2=cbrt(1.5*constant::mathematical::pi*d*0.5*d*0.5*Urmag/growth_rate);
			scalar radius_old=d*0.5;

			// update parcel's radius (minimum of radius_eq1 and radius_eq2) and drop number
			// also zero the RT breakup time and shed_num_drop variable if breakup takes place

			d=2*min(radius_eq1,radius_eq2);


			// parcel->radius_tm1=parcel->radius; ??!?!?!?

			nParticle=nParticle*radius_old*radius_old*radius_old/(d*d*d*0.5*0.5*0.5);

			tcRT=0.0;

			//scalar ndStrip=0.0;

			//- Reset stripped mass to zero
			ms = 0.0;


			//- Update index to 2 to indicate that this parcel underwent enlargement
			KHindex = 2.5;
		}
	}
}


// KH model drop breakup

else
{

	// calculate equilibrium/child drop radius, Eq. 10a in KH model paper referenced in header

	radius_equil=b0_*wave_length;

	// calculate the updated radius, based on Eq. 11 in KH model paper referenced in header

	if(!KHoff_)
	{
		  new_radius=(dOld*0.5+(dt/breakup_timeKH)*radius_equil)/(1.0+(dt/breakup_timeKH));
	}
	else
	{
		new_radius=fmax(new_radius,1.0e-20);
	}

	// save parcel's drop number and calculate updated drop number

	//scalar nParticleOld=nParticle;
	//nParticle=nParticleOld*r*r*r/(new_radius*new_radius*new_radius);

	d=2*new_radius;

	nParticle *= pow3(dOld/d);

	//- Update index to 3 to indicate that this parcel underwent KH breakup
	KHindex = 1.5;

	//- Calculate the mass to be stripped
	scalar ms0 = massKH*(1.0 - pow3(d/dOld));

	//- Update stripped mass
	ms += ms0;
	scalar childMass = ms;

	//- Calculate mass for stripped droplet
	scalar mdStrip = rhopi6*pow3(2*radius_equil);

	//- Calculate number of droplets in stripped mass according to the acual value of dc
	scalar ndStrip = ms/mdStrip;

	//- Update index to 3 to indicate that this parcel underwent KH breakup
	KHindex = 1.5;

	if((ms/mass0 > msLimit_) && (ndStrip >= Nd) && (ms > minimumParcelMass_))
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


// ************************************************************************* //
