



	/********************   Here RT breakup routine starts   **********************/


		// calculate drag coefficient including distortion effects

		scalar  cd = 0;

		if(reRT>1000.0)
		{
			cd=0.424;
		}
		else
		{
			cd=(24.0/reRT)*(1.0+(1.0/6.0)*Foam::pow(reRT,0.6666666666667));
		}

//		#include "distort.H"
		cd=cd*(1.0+2.632*max(0,y));
//		 Pout <<" cd " << cd << endl;

		// calculate acceleration

		scalar  rt_accel=((3.0/8.0)*cd*rhoAmbient*Urmag*Urmag/(rho*d*0.5));

//		scalar  rt_accel=mag(gt);

		// perform bisection method search to determine the maximum growth rate and corresponding
		// wavenumber

		scalar delta_density = fabs(rho-rhoAmbient)+1.0e-10;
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

		scalar term1=(mu+muAmbient)/(rho+rhoAmbient);
		scalar term2=rt_accel*(delta_density)/(rho+rhoAmbient);
		scalar term3=sigma/(rho+rhoAmbient);
		scalar term4=(mu+muAmbient)/(rho+rhoAmbient);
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

		if(wave_lengthRT<d)
		{
			// calculate the breakup time and increment the time since last breakup

			scalar breakup_timeRT=cTau_/omax;
			tcRT += dt;

			if(tcRT>breakup_timeRT)
			{

				// Pout <<" d previous " << d << endl;
				d = 2*wave_lengthRT;
				nParticle *= pow3(dOld/d); //QIyan

				//  Pout <<" d after " << d << endl;
//				if(reitzRT_)
//				{
//					scalar nDrops = d/wave_lengthRT;
//					d = cbrt(d3/nDrops);
//				}


//				nParticle *= nDrops;//pow3(dOld/d); //QIyan


				//- Restore KH stripped mass to 0
				ms = 0.0;

				//- Restore RT distortion lifetime to 0
				tcRT = 0.0;

//				tcRT = -GREAT; //Qiyan

				// restore distortion
				y=0;
				yDot = 0.0;



				//- Put tc equal to -dt to avoid KH enlargement on RT breakup parcels
//				tc = -dt;
//				tc = -GREAT;
//				tc = 0.0;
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


