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

#include "KHRT.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::KHRT<CloudType>::KHRT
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
    minimumDropletDiameter_(0.0),
    constBULength_(false),
    KHonStrippedParcels_(false),
    RTonStrippedParcels_(false),
    KHvelocityDeviation_(false),
    KHoff_(false),
    reitzRT_(false)
{
    Info << "KHRT model " << endl;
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
        this->coeffDict().lookup("minimumDropletDiameter") >> minimumDropletDiameter_;
       // this->coeffDict().template lookup<Switch>("constantBULength") >> constBULength_;
       // Info << "constBULength_" << constBULength_ << endl;
        constBULength_ = this->coeffDict().template lookup<Switch>("constantBULength");
      //  Info << "constBULength_" << constBULength_ << endl;
        KHonStrippedParcels_ = this->coeffDict().template lookup<Switch>("KHonStrippedParcels");
        //this->coeffDict().template lookup<Switch>("KHonStrippedParcels") >> KHonStrippedParcels_;
        RTonStrippedParcels_ = this->coeffDict().template lookup<Switch>("RTonStrippedParcels");
        //this->coeffDict().template lookup<Switch>("RTonStrippedParcels") >> RTonStrippedParcels_;
        KHvelocityDeviation_ = this->coeffDict().template lookup<Switch>("KHvelocityDeviation");
        
       // this->coeffDict().template lookup<Switch>("KHvelocityDeviation") >> KHvelocityDeviation_;
        KHoff_ = this->coeffDict().template lookup<Switch>("KHoff");
        
      //  this->coeffDict().template lookup<Switch>("KHoff") >> KHoff_;
        
        reitzRT_ = this->coeffDict().template lookup<Switch>("reitzRT");
        //this->coeffDict().template lookup<Switch>("reitzRT") >> reitzRT_;
        
        
    }
}


template<class CloudType>
Foam::KHRT<CloudType>::KHRT(const KHRT<CloudType>& bum)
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
    KHonStrippedParcels_(bum.KHonStrippedParcels_),
    RTonStrippedParcels_(bum.RTonStrippedParcels_),
    KHvelocityDeviation_(bum.KHvelocityDeviation_),
    KHoff_(bum.KHoff_),
    reitzRT_(bum.reitzRT_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::KHRT<CloudType>::~KHRT()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
bool Foam::KHRT<CloudType>::update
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

//- Frequency of the fastest growing KH-wave
    scalar omegaKH =
        (0.34 + 0.38*pow(weGas, 1.5))
       /((1.0 + ohnesorge)*(1.0 + 1.4*pow(taylor, 0.6)))
       *sqrt(sigma/(rho*pow3(r)));

//- Corresponding KH wave-length.
    scalar lambdaKH =
        9.02
       *r
       *(1.0 + 0.45*sqrt(ohnesorge))
       *(1.0 + 0.4*pow(taylor, 0.7))
       /pow(1.0 + 0.865*pow(weGas, 1.67), 0.6);
       
//- Store new diameter for possible KH stripped parcels (stable KH diameter)
    scalar dc = 2.0*b0_*lambdaKH;

//- Create a boolean variable to check if RT breakup occurs
    bool isRT = false;
    
/********************   Here RT breakup routine starts   **********************/

//- Check if RT breakup could be applied.
//  If RTonStrippedParcels is on, RT breakup can occur also within breakup
//  length, but only on stripped parcels.
    if(((pWalk > coreLength) || (liquidCore ==-1 && RTonStrippedParcels_)) && (weGas > weberLimit_))
    {
        scalar helpVariable = mag(gt*(rho - rhoc));
        
    //- RT wave number
        scalar KRT = sqrt(helpVariable/(3.0*sigma + vSmall));
        
    //- Wavelength of the fastest growing RT frequency
        scalar lambdaRT = constant::mathematical::twoPi*cRT_/(KRT + vSmall);
        
    //- Check condition on RT distortions
        if(d > lambdaRT && lambdaRT > RTDiameterLimit_)
        {  
        //- Frequency of RT wave
            scalar omegaRT = sqrt
	    (
		2.0*pow(helpVariable, 1.5)
	       /(3.0*sqrt(3.0*sigma)*(rhoc + rho))
	    );
	    
	//- Characteristic RT breakup time
            scalar tauRT = cTau_/(omegaRT + vSmall);
            
        //- Increase RT distortion lifetime
            tcRT += dt;    
            
        //- Check if RT breakup occurs
            if(tcRT > tauRT)
            {  
            //- Update parcel diameter
                
               // Pout <<" d previous " << d << endl;
                d = lambdaRT;
              //  Pout <<" d after " << d << endl;  
                if(reitzRT_)
                {
                    scalar nDrops = d0/lambdaRT;
                    d = cbrt(d03/nDrops);
                }
                
                nParticle *= pow3(dOld/d); //QIyan
                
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

//- Characteristic Kelvin-Helmholtz breakup time
    scalar tauKH = 3.788*b1_*r/(omegaKH*lambdaKH);

//- Check if KH droplet enlargement can be applied (only once for each injected parcel
//  which has not undergone to any breakup)
   
    if(lambdaKH >= r/b0_)
    {
    //- If tc is less than 0 it means that the parcel can't be enlarged
        if(tc < 0.0)
        {
        //- Exit the breakup routine because the parcel can't undergo to any enlargement
          //  Pout <<" KHindex1 " << KHindex << endl;
            return false;
           // Pout <<" KHindex2 " << KHindex << endl;
        
        }
                
    //- Increase KH distortion lifetime
        tc += dt;
        
        if(tc >= tauKH)
        {
        //- Put tc to 0 to avoid any further enlargement
            tc = -dt;

        //- Calculates the new enlarged parcel diameter
            scalar rEq1 = cbrt(0.75*lambdaKH*r*r);
            scalar rEq2 = cbrt(1.5*constant::mathematical::pi*r*r*Urmag/omegaKH);
            //Pout << "r = " << r << " rEq1 = "<< rEq1 << " rEq2 = " << rEq2 << endl;
            d = 2.0*(min(rEq1,rEq2));
            
            nParticle *= pow3(dOld/d); //QIyan
        //- Reset stripped mass to zero
            ms = 0.0;

        //- Reset RT distortions lifetime to 0
            tcRT = 0.0;

        //- Update index to 2 to indicate that this parcel underwent enlargement
            KHindex = 2.5;
        }
    }  
//- Else check if stripping breakup should occur
    else
    {  
    //- If KHonStrippedParcels is off exit the stripping routine to avoid stripping on stripped parcels
        if(((!(KHonStrippedParcels_)) && (liquidCore == -1)) || (d < KHDiameterLimit_) || (weGas < weberLimit_))
        {
            return false;
        }
    
    //- No break-up within coreLength
        if(constBULength_ && KHoff_ && (pWalk <= coreLength))
        {
            return false;
            Pout << " No break-up within coreLength " << endl;
        }   
        
    //- Set tc less than 0 because stripping is starting to occur
        tc = -dt;   
        
    //- Calculate time ratio for the reduction of parent droplets diameter
        scalar fraction = dt/tauKH;  
        
    //- Store the actual diameter of the parent droplets in parcel
       // scalar dOld = d;

    //- Reduce the diameter according to the rate-equation
        d = (fraction*dc + dOld)/(1.0 + fraction); 
        
    //- Calculate the mass to be stripped
        scalar ms0 = massKH*(1.0 - pow3(d/dOld));     
        
    //- Update stripped mass
        ms += ms0;          
        scalar childMass = ms;
        
    //- Calculate mass for stripped droplet
        scalar mdStrip = rhopi6*pow3(dc); 
        
    //- Calculate number of droplets in stripped mass according to the acual value of dc
        scalar ndStrip = ms/mdStrip; 
        
        nParticle *= pow3(dOld/d);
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
            
        //- This routine updates parcel velocity with a normal component
           /* if(KHvelocityDeviation_ && dc > minimumDropletDiameter_)
            {
                scalar newUx = U.component(vector::X);
                scalar newUy = U.component(vector::Y);
                scalar newUz = U.component(vector::Z);

                scalar magUrelX = Urel.component(vector::X);
                scalar magUrelY = Urel.component(vector::Y);
                scalar magUrelZ = Urel.component(vector::Z);

                scalar rrlevl = magUrelX/(sqr(mag(Urel))+SMALL);

                scalar v1x = 1.0-rrlevl*magUrelX;
                scalar v1y = -rrlevl*magUrelY;
                scalar v1z = -rrlevl*magUrelZ;

                if(v1x < SMALL && v1y < SMALL && v1z < SMALL)
                {
                    v1y = 1.0;
                }

                scalar rv1 = 1.0 / sqrt(sqr(v1x) + sqr(v1y) + sqr(v1z));

                scalar en1x=v1x*rv1;
                scalar en1y=v1y*rv1;
                scalar en1z=v1z*rv1;
                scalar v2x=magUrelY*en1z-magUrelZ*en1y;
                scalar v2y=magUrelZ*en1x-magUrelX*en1z;
                scalar v2z=magUrelX*en1y-magUrelY*en1x;

                if(mag(magUrelX) < SMALL && mag(magUrelY) < SMALL && mag(magUrelZ) < SMALL)
                {
                    v2x=0.0;
                    v2y=1.0;
                    v2z=0.0;
                }

                scalar rv2=1.0/sqrt(sqr(v2x)+sqr(v2y)+sqr(v2z));
                scalar en2x=v2x*rv2;
                scalar en2y=v2y*rv2;
                scalar en2z=v2z*rv2;

                scalar delv = 0.188*lambdaKH*omegaKH;

                scalar thv=2.0*constant::mathematical::pi*rndGen.sample01<scalar>();
                scalar costhv=cos(thv);
                scalar sinthv=sin(thv);

                newUx = newUx + delv * (costhv*en1x+sinthv*en2x);
                newUy = newUy + delv * (costhv*en1y+sinthv*en2y);
                newUz = newUz + delv * (costhv*en1z+sinthv*en2z);

                vector Unew(newUx, newUy, newUz);
                newU = Unew;
            }*/
            
        //- Create the new child parcel              
            addParcel = true;  
            
            dChild = dc;
            
            massChild = childMass;
        }        
    }
    
    
    return addParcel;
}


// ************************************************************************* //
