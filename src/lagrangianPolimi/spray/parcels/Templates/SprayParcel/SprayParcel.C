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

#include "SprayParcel.H"
#include "CompositionModel.H"
#include "AtomizationModel.H"
#include "InjectionModel.H"
#include "ConeInjection.H"
#include "eKHRT.H"

// * * * * * * * * * * *  Protected Member Functions * * * * * * * * * * * * //

template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::setCellValues
(
    TrackCloudType& cloud,
    trackingData& td
)
{
    ParcelType::setCellValues(cloud, td);
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::cellValueSourceCorrection
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    ParcelType::cellValueSourceCorrection(cloud, td, dt);
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::calc
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    
    //Pout << "spray calc" << endl;

    typedef typename TrackCloudType::reactingCloudType reactingCloudType;
    const CompositionModel<reactingCloudType>& composition =
        cloud.composition();

    // Check if parcel belongs to liquid core
    if (liquidCore() > 0.5 && cloud.atomization().dormantCore())
    {
        // Liquid core parcels should not experience coupled forces
        cloud.forces().setCalcCoupled(false);
    }

    // Get old mixture composition
    scalarField X0(composition.liquids().X(this->Y()));

    // Check if we have critical or boiling conditions
    scalar TMax = composition.liquids().Tc(X0);
    const scalar T0 = this->T();
    const scalar pc0 = td.pc();

	const scalar pSat = composition.liquids().pv(pc0, T0, X0);


    /*
    
    // Pelosin: removed TMax limit to estimate flash boiling
    
    if (composition.liquids().pv(pc0, T0, X0) >= pc0*0.999)
    {
        // Set TMax to boiling temperature
        TMax = composition.liquids().pvInvert(pc0, X0);
    }
    */

    // Set the maximum temperature limit
    cloud.constProps().setTMax(TMax);
    
    // Store the parcel properties
    this->Cp() = composition.liquids().Cp(pc0, T0, X0);
    sigma_ = composition.liquids().sigma(pc0, T0, X0);
    const scalar rho0 = composition.liquids().rho(pc0, T0, X0);
    this->rho() = rho0;
    const scalar mass0 = this->mass();
    mu_ = composition.liquids().mu(pc0, T0, X0);

    ParcelType::calc(cloud,td, dt);

    if (td.keepParticle)
    {
        // Reduce the stripped parcel mass due to evaporation
        // assuming the number of particles remains unchanged
        this->ms() -= this->ms()*(mass0 - this->mass())/mass0;

        // Update Cp, sigma, density and diameter due to change in temperature
        // and/or composition
        scalar T1 = this->T();
        scalarField X1(composition.liquids().X(this->Y()));

        this->Cp() = composition.liquids().Cp(td.pc(), T1, X1);

        sigma_ = composition.liquids().sigma(td.pc(), T1, X1);

        scalar rho1 = composition.liquids().rho(td.pc(), T1, X1);
        this->rho() = rho1;

        mu_ = composition.liquids().mu(td.pc(), T1, X1);

        scalar d1 = this->d()*cbrt(rho0/rho1);
        this->d() = d1;
        
        // effervescent breakup
		const scalar Cp0 = composition.liquids().Cp(td.pc(), T1, X1);

		scalar tbubble =  this->age();

		//if ((tbubble == 0) && (pSat > pc0) && cloud.effervescentBreakup().active())
		if ((tbubble == 0) && (pSat > pc0) && cloud.effervescentBreakup().active() && (this->liquidCore() >=0))
		{
		    calcflashBoilingReduction(cloud, td, dt, mu_, sigma_, pSat, pc0);
		    Ri0_ = 2.0*sigma_/(pSat-pc0);
		    Ro0_ = d0_*0.5;
		    eta0_ = 0.05 *d0_*0.5;
		}

        if ( pSat > pc0 && cloud.effervescentBreakup().active() && (this->liquidCore() >=0))
		{
		    calcEffervescentBreakup(cloud, td, dt, mu_, sigma_, pSat, pc0, Cp0);
		}
		
        if (liquidCore() > 0.5)
        {
            calcAtomization(cloud, td, dt);

            // Preserve the total mass/volume by increasing the number of
            // particles in parcels due to breakup
            scalar d2 = this->d();
            this->nParticle() *= pow3(d1/d2);
        }
        else
        {
            calcBreakup(cloud, td, dt);
        }
    }

    // Restore coupled forces
    cloud.forces().setCalcCoupled(true);
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::calcAtomization
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    typedef typename TrackCloudType::reactingCloudType reactingCloudType;
    const CompositionModel<reactingCloudType>& composition =
        cloud.composition();

    typedef typename TrackCloudType::sprayCloudType sprayCloudType;
    
    typedef typename TrackCloudType::kinematicCloudType kinematicCloudType;
    
    const AtomizationModel<sprayCloudType>& atomization =
        cloud.atomization();

    // Average molecular weight of carrier mix - assumes perfect gas
    scalar Wc = td.rhoc()*RR*td.Tc()/td.pc();
    scalar R = RR/Wc;
    scalar Tav = atomization.Taverage(this->T(), td.Tc());

    // Calculate average gas density based on average temperature
    scalar rhoAv = td.pc()/(R*Tav);

    scalar soi = cloud.injectors().timeStart();
    scalar currentTime = cloud.db().time().value();
    const vector& pos = this->position();
    const vector& injectionPos = this->position0();

    // Disregard the continuous phase when calculating the relative velocity
    // (in line with the deactivated coupled assumption)
    scalar Urel = mag(this->U());

    scalar t0 = max(0.0, currentTime - this->age() - soi);
    scalar t1 = min(t0 + dt, cloud.injectors().timeEnd() - soi);

    // This should be the vol flow rate from when the parcel was injected
    scalar volFlowRate = cloud.injectors().volumeToInject(t0, t1)/dt;

    scalar chi = 0.0;
    if (atomization.calcChi())
    {
        chi = this->chi(cloud, td, composition.liquids().X(this->Y()));
    }
    
    scalar dInj =  cloud.injectors()[this->injector()].diameter();

        vector dirInj = Zero;
    scalar thetaOuter  = 0.0;    

    const InjectionModel<kinematicCloudType>& refInjectorPlume = cloud.injectors()[this->injector()];    

    if(isA<ConeInjection<kinematicCloudType>>(refInjectorPlume))
    {         
        const ConeInjection<kinematicCloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(cloud.injectors()[this->injector()]);  
                 
        dInj = refConeInjectorPlume.dOuter();
        dirInj = refConeInjectorPlume.direction().value(0);
        thetaOuter = degToRad(refConeInjectorPlume.thetaOuter(currentTime - soi, this->rho(), cloud.rhoAmbient()));
    }

    atomization.update
    (
        dt,
        this->d(),
        this->liquidCore(),
        this->tc(),
        this->tcRT(),
        this->rho(),
        mu_,
        sigma_,
        volFlowRate,
        rhoAv,
        Urel,
        pos,
        injectionPos,
        dInj,
        dirInj,
        thetaOuter,
        cloud.pAmbient(),
        chi,
        cloud.rndGen(),
        cloud.rhoAmbient(),
        cloud.muAmbient(),
        this->d0(),
        this->U0(),       
        this->age()
    );

   /* atomization.update
    (
        dt,
        this->d(),
        this->liquidCore(),
        this->tc(),
        this->rho(),
        mu_,
        sigma_,
        volFlowRate,
        rhoAv,
        Urel,
        pos,
        injectionPos,
        dInj,
        cloud.injectors()[this->injector()].actualDirection(0),
        cloud.injectors()[this->injector()].actualThetaOuter(0),
        cloud.pAmbient(),
        chi,
        cloud.rndGen(),
        cloud.rhoAmbient(),
        cloud.muAmbient(),
        this->d0(),
        mag(this->U0()),       
        this->age(),
        this->U()
    );*/
}

template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::calcEffervescentBreakup
(
    TrackCloudType& cloud,
	trackingData& td,
	const scalar dt,
	const scalar mu,
	const scalar sigma,
	const scalar pSatu,
	const scalar pc,
	const scalar Cpblob
)
{

    /*
    const typename TrackCloudType::parcelType& p =
        static_cast<const typename TrackCloudType::parcelType&>(*this);
        
    typename TrackCloudType::parcelType::trackingData& ttd =
        static_cast<typename TrackCloudType::parcelType::trackingData&>(td);
    */
    
    // Average molecular weight of carrier mix - assumes perfect gas
    scalar Wc = td.rhoc()*RR*td.Tc()/td.pc();
    scalar R = RR/Wc;
    scalar Tav = cloud.atomization().Taverage(this->T(), td.Tc());

	scalar dInj =  cloud.injectors()[this->injector()].diameter();

	scalar rhoAv = td.pc()/(R*Tav);
	scalar muAv = td.muc();

	// rho gas outside
	scalar rhoGasO = rhoAv;

	// gas inside density (from state equation??)

	scalar Tblob = this->T();

	scalar rhoGasI = pSatu/R/Tblob;

	// sound speed calculation

	const scalar kappaBlob = Cpblob / (Cpblob- R);

	const scalar Usound =sqrt(kappaBlob*pSatu/rhoGasI);

	cloud.effervescentBreakup().update
	(
			dt,
			this->d(),
			this->tcEb(),
			this->nParticle(),
			this->d0(),
			this->rho(),
			mu_,
			sigma_,
			this->U(),
			rhoAv,
			muAv,
			dInj,
			cloud.pAmbient(),
			cloud.rndGen(),
			cloud.rhoAmbient(),
			cloud.muAmbient(),
			Usound,
			Ri0_,
			Ur_,
			kbt_,
			Vo_,
			pSatu,
			rhoGasI,
			rhoGasO,
			eta0_,
			Ro0_
	);
}

template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::calcflashBoilingReduction
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt,
    const scalar mu,
    const scalar sigma,
    const scalar pSatu,
    const scalar pc
)
{
	typedef typename TrackCloudType::reactingCloudType reactingCloudType;
	const CompositionModel<reactingCloudType>& composition =
			cloud.composition();

    scalarField X1(composition.liquids().X(this->Y()));

    scalar thetac = 45.78; // in degree!!!

    scalar Delta = this->rho() - cloud.rhoAmbient();

    scalar rhoStar = Delta / cloud.rhoAmbient();

    scalar Y=(-3*pow(10,-6)*td.pc()/100000)+4.7965;  //Esponente della densità del sito di nucleazione

    scalar hl= composition.liquids().hl(pc, this->T(), X1);

    scalar Tsat = composition.liquids().pvInvert(pc, X1);

    //const vector g = cloud.g().value();

    scalar Db=2.64*thetac*pow((sigma/9.81/Delta),(0.5))*pow(rhoStar,0.9)/100000; //diametro di partenza bolla [m]

    scalar F=2.157*pow(rhoStar,-3.12)*pow(1+(0.0049*rhoStar),4.13)/10000000; //Funzione di proprietà

    scalar Nnu = pow((Db*(this->T()-Tsat)*cloud.rhoAmbient()*hl)/(2*sigma*Tsat),Y); //Densità del sito di nucleazione adimensionale

    scalar Nnuc=(1/pow(Db,2))*Nnu*F;  //Densità del sito di nucleazione [m^-2]

    scalar f = (1.18/Db)*pow(sigma*9.81*Delta/pow(this->rho(),2),0.25); //Frequenza delle bolle in partenza [s^-1]

    scalar vb = (4/3)*Foam::constant::mathematical::pi*pow(Db/2,3); //Volume bolla di partenza [m^3]

    scalar Snozzle=Foam::constant::mathematical::pi*pow(this->d0(),2)*0.25;  //Superficie interna ugello [m^2]

    scalar VdotVap=Nnuc*vb*f*Snozzle; //Portata volumetrica di vapore[m^3/s]

    scalar VdotTot =Snozzle*mag(this->U()); //Portata volumetrica totale [m^3/s]

    if (VdotTot<1e-10)
    {
        return;
    }

    //scalar reductionFactor = max(0,(VdotTot-VdotVap)/VdotTot);

    scalar VdotLiq = max(VdotTot-VdotVap, scalar(0)); //Portata volumetrica del liquido [m^3/s]

    this->d() = sqrt(4.0*VdotLiq/Foam::constant::mathematical::pi/mag(this->U()));

	this->nParticle() *= pow3(this->d0()/this->d());

	this->d0() = this->d();

}

template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::calcBreakup
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    const typename TrackCloudType::parcelType& p =
        static_cast<const typename TrackCloudType::parcelType&>(*this);
    typename TrackCloudType::parcelType::trackingData& ttd =
        static_cast<typename TrackCloudType::parcelType::trackingData&>(td);

    const typename TrackCloudType::forceType& forces = cloud.forces();
    
    const vector& pos = this->position();
    const vector& injectionPos = this->position0();
    
    scalar dInj =  cloud.injectors()[this->injector()].diameter();

    const BreakupModel<TrackCloudType>& refBreakupModel = cloud.breakup();    

    if 
    (
        cloud.breakup().solveOscillationEq()
        ||
        isA<eKHRT<TrackCloudType>>(refBreakupModel)
    )
    {
        solveTABEq(cloud, td, dt);
    }

    // Average molecular weight of carrier mix - assumes perfect gas
    scalar Wc = td.rhoc()*RR*td.Tc()/td.pc();
    scalar R = RR/Wc;
    scalar Tav = cloud.atomization().Taverage(this->T(), td.Tc());

    // Calculate average gas density based on average temperature
    scalar rhoAv = td.pc()/(R*Tav);
    scalar muAv = td.muc();
    vector Urel = this->U() - td.Uc();
    scalar Urmag = mag(Urel);
    scalar Re = this->Re(rhoAv, this->U(), td.Uc(), this->d(), muAv);

    const scalar mass = p.mass();
    const forceSuSp Fcp = forces.calcCoupled(p, ttd, dt, mass, Re, muAv);
    const forceSuSp Fncp = forces.calcNonCoupled(p, ttd, dt, mass, Re, muAv);
    this->tMom() = mass/(Fcp.Sp() + Fncp.Sp());

    const vector g = cloud.g().value();

    scalar parcelMassChild = 0.0;
    scalar dChild = 0.0;
    if
    (
        cloud.breakup().update
        (
            dt,
            g,
            this->d(),
            this->liquidCore(),
            this->tc(),
            this->tcRT(),
            this->ms(),
            this->nParticle(),
            this->KHindex(),
            this->y(),
            this->yDot(),
            this->d0(),
            this->rho(),
            mu_,
            sigma_,
            this->U(),
            rhoAv,
            muAv,
            Urel,
            Urmag,
            this->tMom(),
            dChild,
            parcelMassChild, //scalar& massChild from breakup models
            pos,
            injectionPos,
            dInj,
            cloud.pAmbient(),
            cloud.rndGen(),
            cloud.rhoAmbient(),
            cloud.muAmbient()
        )
    )
    {
        scalar Re = rhoAv*Urmag*dChild/muAv;

        // Add child parcel as copy of parent
        SprayParcel<ParcelType>* child = new SprayParcel<ParcelType>(*this);
        child->origId() = this->getNewParticleID();
        child->d() = dChild;
        child->d0() = dChild;
        const scalar massChild = child->mass();
        child->mass0() = massChild;
        child->nParticle() = parcelMassChild/massChild;

        const forceSuSp Fcp =
            forces.calcCoupled(*child, ttd, dt, massChild, Re, muAv);
        const forceSuSp Fncp =
            forces.calcNonCoupled(*child, ttd, dt, massChild, Re, muAv);

        child->age() = 0.0;
        child->tcEb() = -GREAT;
        child->liquidCore() = -0.7;//0.0;
        child->KHindex() = this->KHindex() + 2.0;//1.0
        child->y() = cloud.breakup().y0();
        child->yDot() = cloud.breakup().yDot0();
        child->tc() = 0.0;
        child->tcRT() = 0.0;
        child->ms() = this->ms();//-great;
        child->injector() = this->injector();
        child->collisionIndex() = this->collisionIndex();
        child->tMom() = massChild/(Fcp.Sp() + Fncp.Sp());
        child->user() = 0.0;
        child->calcDispersion(cloud, td, dt);

        cloud.addParticle(child);
    }
}


template<class ParcelType>
template<class TrackCloudType>
Foam::scalar Foam::SprayParcel<ParcelType>::chi
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalarField& X
) const
{
    // Modifications to take account of the flash boiling on primary break-up

    typedef typename TrackCloudType::reactingCloudType reactingCloudType;
    const CompositionModel<reactingCloudType>& composition =
        cloud.composition();

    scalar chi = 0.0;
    scalar T0 = this->T();
    scalar p0 = td.pc();
    scalar pAmb = cloud.pAmbient();

    scalar pv = composition.liquids().pv(p0, T0, X);

    forAll(composition.liquids(), i)
    {
        if (pv >= 0.999*pAmb)
        {
            // Liquid is boiling - calc boiling temperature

            const liquidProperties& liq = composition.liquids().properties()[i];
            scalar TBoil = liq.pvInvert(p0);

            scalar hl = liq.hl(pAmb, TBoil);
            scalar iTp = liq.h(pAmb, T0) - pAmb/liq.rho(pAmb, T0);
            scalar iTb = liq.h(pAmb, TBoil) - pAmb/liq.rho(pAmb, TBoil);

            chi += X[i]*(iTp - iTb)/hl;
        }
    }

    chi = min(1.0, max(chi, 0.0));

    return chi;
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::SprayParcel<ParcelType>::solveTABEq
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    const scalar& TABCmu = cloud.breakup().TABCmu();
    const scalar& TABtwoWeCrit = cloud.breakup().TABtwoWeCrit();
    const scalar& TABComega = cloud.breakup().TABComega();

    scalar r = 0.5*this->d();
    scalar r2 = r*r;
    scalar r3 = r*r2;

    // Inverse of characteristic viscous damping time
    scalar rtd = 0.5*TABCmu*mu_/(this->rho()*r2);

    // Oscillation frequency (squared)
    scalar omega2 = TABComega*sigma_/(this->rho()*r3) - rtd*rtd;

    if (omega2 > 0)
    {
        scalar omega = sqrt(omega2);
        scalar We =
            this->We(td.rhoc(), this->U(), td.Uc(), r, sigma_)/TABtwoWeCrit;

        // Initial values for y and yDot
        scalar y0 = this->y() - We;
        scalar yDot0 = this->yDot() + y0*rtd;

        // Update distortion parameters
        scalar c = cos(omega*dt);
        scalar s = sin(omega*dt);
        scalar e = exp(-rtd*dt);

        this->y() = We + e*(y0*c + (yDot0/omega)*s);
        this->yDot() = (We - this->y())*rtd + e*(yDot0*c - omega*y0*s);
    }
    else
    {
        // Reset distortion parameters
        this->y() = 0;
        this->yDot() = 0;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ParcelType>
Foam::SprayParcel<ParcelType>::SprayParcel(const SprayParcel<ParcelType>& p)
:
    ParcelType(p),
    d0_(p.d0_),
    position0_(p.position0_),
    sigma_(p.sigma_),
    mu_(p.mu_),
    liquidCore_(p.liquidCore_),
    KHindex_(p.KHindex_),
    y_(p.y_),
    yDot_(p.yDot_),
    tc_(p.tc_),
    tcRT_(p.tcRT_),
    ms_(p.ms_),
    //injector_(p.injector_),
    tMom_(p.tMom_),
    user_(p.user_),
    Ri0_(p.Ri0_),
    Ur_(p.Ur_),
    kbt_(p.kbt_),
    Vo_(0),
    eta0_(p.eta0_), //GGG
    Ro0_(p.Ro0_) //GGG
{}


template<class ParcelType>
Foam::SprayParcel<ParcelType>::SprayParcel
(
    const SprayParcel<ParcelType>& p,
    const polyMesh& mesh
)
:
    ParcelType(p, mesh),
    d0_(p.d0_),
    position0_(p.position0_),
    sigma_(p.sigma_),
    mu_(p.mu_),
    liquidCore_(p.liquidCore_),
    KHindex_(p.KHindex_),
    y_(p.y_),
    yDot_(p.yDot_),
    tc_(p.tc_),
    tcRT_(p.tcRT_),
    ms_(p.ms_),
    //injector_(p.injector_),
    tMom_(p.tMom_),
    user_(p.user_),
    Ri0_(p.Ri0_),
    Ur_(p.Ur_),
    kbt_(p.kbt_),
    Vo_(0),
    eta0_(p.eta0_), //GGG
    Ro0_(p.Ro0_) //GGG
{}


// * * * * * * * * * * * * * * IOStream operators  * * * * * * * * * * * * * //

#include "SprayParcelIO.C"


// ************************************************************************* //
