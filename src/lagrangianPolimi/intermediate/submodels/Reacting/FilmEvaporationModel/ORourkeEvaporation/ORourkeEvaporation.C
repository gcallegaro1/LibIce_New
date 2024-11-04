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

#include "ORourkeEvaporation.H"
#include "specie.H"
#include "mathematicalConstants.H"
#include "momentumTransportModel.H"
#include "wallFvPatch.H"

using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class CloudType>
Foam::tmp<Foam::volScalarField> Foam::ORourkeEvaporation<CloudType>::kModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.k();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}


template<class CloudType>
Foam::tmp<Foam::scalarField> Foam::ORourkeEvaporation<CloudType>::calcXc
(
    const label celli
) const
{
    scalarField Xc(this->owner().thermo().carrier().Y().size());

    forAll(Xc, i)
    {
        Xc[i] =
            this->owner().thermo().carrier().Y()[i][celli]
           /this->owner().thermo().carrier().Wi(i);
    }

    return Xc/sum(Xc);
}


template<class CloudType>
Foam::scalar Foam::ORourkeEvaporation<CloudType>::Sh
(
    const scalar Re,
    const scalar Sc
) const
{
    return 2.0 + 0.6*Foam::sqrt(Re)*cbrt(Sc);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeEvaporation<CloudType>::ORourkeEvaporation
(
    const dictionary& dict,
    CloudType& owner
)
:
    FilmEvaporationModel<CloudType>(dict, owner, typeName),
    liquids_(owner.thermo().liquids()),
    activeLiquids_(this->coeffDict().lookup("activeLiquids")),
    liqToCarrierMap_(activeLiquids_.size(), -1),
    liqToLiqMap_(activeLiquids_.size(), -1),
    kPtr_(nullptr),
    ownK_(false)
{
    if (activeLiquids_.size() == 0)
    {
        WarningInFunction
            << "Evaporation model selected, but no active liquids defined"
            << nl << endl;
    }
    else
    {
        Info<< "Participating liquid species:" << endl;

        // Determine mapping between liquid and carrier phase species
        forAll(activeLiquids_, i)
        {
            Info<< "    " << activeLiquids_[i] << endl;
            liqToCarrierMap_[i] =
                owner.composition().carrierId(activeLiquids_[i]);
        }

        // Determine mapping between model active liquids and global liquids
        const label idLiquid = owner.composition().idLiquid();
        forAll(activeLiquids_, i)
        {
            liqToLiqMap_[i] =
                owner.composition().localId(idLiquid, activeLiquids_[i]);
        }
    }
}


template<class CloudType>
Foam::ORourkeEvaporation<CloudType>::ORourkeEvaporation
(
    const ORourkeEvaporation<CloudType>& pcm
)
:
    FilmEvaporationModel<CloudType>(pcm),
    liquids_(pcm.owner().thermo().liquids()),
    activeLiquids_(pcm.activeLiquids_),
    liqToCarrierMap_(pcm.liqToCarrierMap_),
    liqToLiqMap_(pcm.liqToLiqMap_),
    kPtr_(nullptr),
    ownK_(false)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeEvaporation<CloudType>::~ORourkeEvaporation()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
template<class CloudType>
void Foam::ORourkeEvaporation<CloudType>::cacheFields(const bool store)
{
	if (store)
	{
		tmp<volScalarField> tk = kModel();
		if (tk.isTmp())
		{
		    kPtr_ = tk.ptr();
		    ownK_ = true;
		}
		else
		{
		    kPtr_ = &tk();
		    ownK_ = false;
		}
	}
}

template<class CloudType>
Foam::scalar Foam::ORourkeEvaporation<CloudType>::wallFuncCoeffs
(
    const label pI,
	const label fI,
	const scalar Dab,
    const scalar rhoc,
    const scalar kappac,
    const scalar Cpc,
    const label index,
    const scalar MVap
) const
{
	const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );
    
    // Mass transfer Coefficient
	scalar Hy = 0;
	
    // Heat transfer Coefficient w.o. mass transfer
	scalar Ht = 0;
	
    // Heat transfer Coefficient w. mass transfer
	scalar Ht1 = 0;
	
    if (!obr.foundObject<momentumTransportModel>(turbName))
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);
    }
    else
    {
        
        Pout << "Found turbulence model" << endl;
    
        const momentumTransportModel& turbModel =
            obr.lookupObject<momentumTransportModel>(turbName);

		// Turbulent kinetic energy
		const tmp<volScalarField> tk = turbModel.k();
		const volScalarField& k = tk();
		const scalarField& kwc = k.boundaryField()[pI].patchInternalField();
		const scalar kwcFI = kwc[fI];

        Pout << "kwcFI, patch is = " << k.mesh().boundary()[pI].name() << endl;
		
		// Laminar viscosity
		const tmp<scalarField> tnuw = turbModel.nu(pI);
		const scalarField& nuw = tnuw();
		
		const tmp<scalarField> tmuw = turbModel.mu(pI);
		const scalarField& muw = tmuw();

		// Turbulent viscosity
		const tmp<scalarField> tnutw = turbModel.nut(pI);
		const scalarField& nutw = tnutw();
		
		const tmp<scalarField> tmutw = turbModel.mut(pI);
		const scalarField& mutw = tmutw();
		
	    //Cmu coeff
	    const dictionary& turbCoeff = turbModel.coeffDict();
	    const scalar Cmu = turbCoeff.lookup<scalar>("Cmu");
	    

		//yPlus
		const scalarField& y = turbModel.y()[pI];

        const scalar yFI = y[fI]; 

	    Pout << "fI = " << fI << ", size = " << y.size() << ", max = " << max(y) << ", min = " << min(y) << endl;                
        
		const scalar yPlusFI = pow025(Cmu)*yFI*sqrt(max(0.1,kwcFI))/nuw[fI];

	    Pout << "yFI = " << yFI << ", sqrt(max(0.1,kwcFI)) = " << sqrt(max(0.1,kwcFI)) << endl; 

		//Schmidt numbers
	    const scalar Sc = nuw[fI]/(Dab + rootVSmall); // Laminar
	    const scalar ScT = nutw[fI]/(Dab + rootVSmall); // Turbulent
	        
		//Prandtl numbers
	    const scalar Pr = muw[fI]*Cpc/(kappac + rootVSmall); // Laminar
	    const scalar PrT = mutw[fI]*Cpc/(kappac + rootVSmall); // Turbulent
	    
	    const scalar yPlusCrit = 11.05;
	    
	    const scalar num = rhoc*pow025(Cmu)*sqrt(max(kwcFI,0.1));
	    const scalar MVapAd = MVap/(num + rootVSmall);
	    
	    Pout << "yPlusFI = " << yPlusFI << ", Sc = " << Sc << endl; 
	    
	    const scalar deny = yPlusFI*Sc;
	    const scalar dent = yPlusFI*Pr;
		const scalar yRatio = yPlusFI/yPlusCrit;

	    if (yPlusFI > yPlusCrit)
	    {

            Pout << "yPlusFI > yPlusCrit, deny = " << deny << endl;	    

	    	Hy = num/(deny/yRatio + ScT/0.433*log(yRatio));
	    	
	    	Ht = Cpc*num/(dent/yRatio + PrT/0.433*log(yRatio));
	    	
	    	scalar yRatioExp = MVapAd*PrT/0.433;
	    	
	    	Ht1 = Cpc*MVap/(exp(yPlusCrit*MVapAd*Pr)*Foam::pow(yRatio,yRatioExp) - 1);
	    }
	    else
	    {

            Pout << "yPlusFI <= yPlusCrit" << endl;	   

            Pout << "num = " << num << ", deny = " << deny << endl;	   
             	    
	    	Hy = num/deny;

            Pout << "dent = " << dent << endl;	   
	    	
	    	Ht = Cpc*num/dent;

            Pout << "exp(yPlusFI*MVapAd*Pr) - 1 = " << exp(yPlusFI*MVapAd*Pr) - 1 << endl;	   
            	    	
	    	Ht1 = Cpc*MVap/(exp(yPlusFI*MVapAd*Pr) - 1);
	    }
	    
        Pout << "finished calculate" << endl;	    

    }
    if (index == 0)
    {
    	return Hy;
	}
	if (index == 1)
	{
		return Ht;
	}   
	if (index == 2)
	{
		return Ht1;
	}   
}

template<class CloudType>
void Foam::ORourkeEvaporation<CloudType>::calculate
(
    const scalar dt,
    const label celli,
    const scalar Re,
    const scalar Pr,
    const scalar d,
    const scalar nu,
    scalar& T,
    const scalar Ts,
    const scalar pc,
    const scalar Tc,
    const scalarField& X,
    scalarField& dMassFilm,
    const bool active,
    const label pI,
	const label fI,
    const scalar nuT,
    const scalar nParticle,
    const scalar rhoc,
    const scalar hs,
    scalar& dhsTrans,
    const scalar V,
    bool film
) 
{
    // immediately evaporate mass that has reached critical condition
    if ((liquids_.Tc(X) - T) < small)
    {
        if (debug)
        {
            WarningInFunction
                << "Parcel reached critical conditions: "
                << "evaporating all available mass" << endl;
        }

        forAll(activeLiquids_, i)
        {
            const label lid = liqToLiqMap_[i];
            dMassFilm[lid] = great;
        }

        return;
    }
	const fvMesh& mesh = this->owner().mesh();
        
	// Read impingement source terms
			
    const volScalarField& mDotImp = 
    	mesh.lookupObject<volScalarField>(this->owner().name() + ":oldMassImpingementRate");
    	
    const volScalarField& qDotImp = 
    	mesh.lookupObject<volScalarField>(this->owner().name() + ":oldThermalImpingementRate");
    	
    const volScalarField& hFilm = 
    	mesh.lookupObject<volScalarField>(this->owner().name() + ":filmHeight");
    	 
    const volScalarField& TGas = 
    	mesh.lookupObject<volScalarField>("T");
    	
    // construct carrier phase species volume fractions for cell, celli
    const scalarField XcMix(calcXc(celli));
    
    scalar kappac = 0;
    scalar Cpc = 0;
    
	forAll(this->owner().thermo().carrier().Y(), i)
	{
		scalar Yc = this->owner().thermo().carrier().Y()[i][celli];
		kappac += Yc*this->owner().thermo().carrier().kappa(i, pc, Tc);
		Cpc += Yc*this->owner().thermo().carrier().Cp(i, pc, Tc);
	}

    // calculate mass transfer of each specie in liquid
    forAll(activeLiquids_, i)
    {
    	scalar mDotVapP = 0.0;

	    const label gid = liqToCarrierMap_[i];
	    const label lid = liqToLiqMap_[i];

        //Face film height
		const scalar hFilmFace = hFilm.boundaryField()[pI][fI];

        scalar TNew = 0;

        // To bypass mapping error for full-cycle simulations
        if (hFilmFace == 0)
        {
            WarningIn("Film Height = 0, pass to stick " + this->owner().mesh().boundaryMesh()[pI].name())  <<  endl;
            film = false;
            TNew = T;
            break;
        }

	    // liquid density
	    const scalar rhol = liquids_.properties()[lid].rho(pc, T);

	    // liquid heat capacity
	    const scalar Cpl = liquids_.properties()[lid].Cp(pc, T);
	    
	    // liquid conductivity
	    const scalar kappal = liquids_.properties()[lid].kappa(pc, T);


		
		//Face heat impingement heat source
		const scalar qDotFace = qDotImp.boundaryField()[pI][fI];
		
		//Face mass impingement heat source
		const scalar mDotFace = mDotImp.boundaryField()[pI][fI];
		
		//Wall  temperature
		const scalar Tw = TGas.boundaryField()[pI][fI];

		// heat transfer coefficient 
		const scalar Ht = wallFuncCoeffs(pI,fI,0.0,rhoc,kappac,Cpc,1,SMALL);

		// Equation coefficients 	
    	const scalar A = rhol*hFilmFace*Cpl/dt;
    	
    	const scalar B = 2.0*kappal/hFilmFace;
    	
    	const scalar C = 1.0 + Ht/B;
    	
    	const scalar D = 2.0 + A/B;
    	
    	const scalar F = qDotFace - hs*mDotFace;

    	//Initial film parcel temperature without mass transfer
    	TNew = (Ht/B*Tc + C*(A/B*T + Tw + F/B))/(C*D - 1);

        for (label i=0; i<50; i++)
        {
			scalar TOld = TNew;
			        	
			const scalar A = rhol*hFilmFace*Cpl/dt;
			
			const scalar B = qDotFace - hs*mDotFace;
			
			const scalar C = 2.0*kappal/hFilmFace;
			
			// surface temperature at the film/gas  interface (film energy equation)
			const scalar Tsp = (A*(TNew - T) - B)/C + 2.0*TNew - Tw;
			
			// Bounded T to access liquid properties
		   	const scalar TSat = liquids_.properties()[lid].pvInvert(pc);
		   	const scalar TLim = min(Tsp,0.99*TSat);

			// vapour diffusivity [m^2/s] VALUTARE CHE TEMPERATURA USARE
			const scalar Dab = liquids_.properties()[lid].D(pc, TLim);
		    
			// mass transfer coefficient 
			scalar Hy = wallFuncCoeffs(pI,fI,Dab,rhoc,kappac,Cpc,0,1);
		   	
		    const scalar pSat = liquids_.properties()[lid].pv(pc, TLim);
		    
		    const scalar hlv = liquids_.properties()[lid].hl(pc, TLim);
		    // surface molar fraction - Raoult's Law SIAMO SICURI CHE SIA GIUSTA?
		    const scalar Xs = min(1.0,X[lid]*pSat/pc);

		    // carrier phase concentration
		    const scalar Xc = XcMix[gid];
		    const scalar Yc = this->owner().thermo().carrier().Y()[gid][celli];

		    // molar ratio
		    const scalar Xr = (Xs - Xc)/max(small, 1.0 - Xs);
		    		    
		    // mass vaporization rate
		    mDotVapP = Hy*log(1.0 + Xr);
		    
		    // heat transfer coefficient 
			scalar Ht = wallFuncCoeffs(pI,fI,Dab,rhoc,kappac,Cpc,2,mDotVapP);

			// heat transfer film-gas
			scalar qDotGas = Ht*(Tc - Tsp);
			
			// heat conduced film
			scalar QCondFilm = C*(Tsp - TNew);
			
			// heat evaporation
			scalar QEvaporation = hlv*mDotVapP;
			
			scalar QRes = qDotGas - QCondFilm - QEvaporation;
			
			// New Temperature
			TNew = TNew + 0.7*QRes/(A + 2.0*C);
	    	
            if (mag(TNew - TOld)/TOld < 1e-3 && mag(QRes) < 100e3)
            {
                break;
            }
            
        }
        
        // Update parcel temperature
		T = TNew;
		
        // mass transfer [kg]
        const scalar dV = V*mDotVapP*dt/(rhol*hFilmFace); //1.0 - mDotVapP*dt/rhol*hFilmFace;

        dMassFilm[lid] += rhol*dV; //rhol*dV;
        
        const scalar dVA = nParticle*dV;
        
        bool hFilmAdj = this->owner().patchInteraction().correctFilmHeight(pI,fI,dVA);
       
    }
}


template<class CloudType>
Foam::scalar Foam::ORourkeEvaporation<CloudType>::dh
(
    const label idc,
    const label idl,
    const scalar p,
    const scalar T
) const
{
    scalar dh = 0;

    typedef FilmEvaporationModel<CloudType> parent;
    switch (parent::enthalpyTransfer_)
    {
        case (parent::etLatentHeat):
        {
            dh = liquids_.properties()[idl].hl(p, T);
            break;
        }
        case (parent::etEnthalpyDifference):
        {
            scalar hc = this->owner().composition().carrier().Ha(idc, p, T);
            scalar hp = liquids_.properties()[idl].h(p, T);

            dh = hc - hp;
            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unknown enthalpyTransfer type" << abort(FatalError);
        }
    }

    return dh;
}


template<class CloudType>
Foam::scalar Foam::ORourkeEvaporation<CloudType>::Tvap
(
    const scalarField& X
) const
{
    return liquids_.Tpt(X);
}


template<class CloudType>
Foam::scalar Foam::ORourkeEvaporation<CloudType>::TMax
(
    const scalar p,
    const scalarField& X
) const
{
    return liquids_.pvInvert(p, X);
}


// ************************************************************************* //
