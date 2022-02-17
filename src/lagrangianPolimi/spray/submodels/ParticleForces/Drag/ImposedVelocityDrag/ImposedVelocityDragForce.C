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

#include "ImposedVelocityDragForce.H"
#include "InjectionModel.H"
#include "KinematicCloud.H"
#include "ConeInjection.H"

// * * * * * * * * * * * * *  Static Member Functions  * * * * * * * * * * * //

template<class CloudType>
Foam::scalar Foam::ImposedVelocityDragForce<CloudType>::CdRe(const scalar Re)
{
    if (Re > 1000.0)
    {
        return 0.424*Re;
    }
    else
    {
        return 24.0*(1.0 + 1.0/6.0*pow(Re, 2.0/3.0));
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ImposedVelocityDragForce<CloudType>::ImposedVelocityDragForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    Us_(this->mesh().template lookupObject<volVectorField>("U")),
   // Ctb_(this->coeffs().template lookup<scalar>("Ctb")),
 //   nOfBreakupLen_(this->coeffs().template lookup<scalar>("nOfBreakupLen")),
    firstTimeStep_(true),
    disAcct_(Zero),
    liquids_
    (
        owner.db().template lookupObject<SLGThermo>("SLGThermo").liquids()
    ),
    penetrationCalcMethod_
    (
        this->coeffs().lookup("penetrationCalcMethod")
    )

{

    
    if ((penetrationCalcMethod_ != "Hiroyasu")&&(penetrationCalcMethod_ != "VonRotz"))
    {
        
        FatalErrorInFunction
            << "penetrationCalcMethod must be either 'Hiroyasu'"
            << " or 'VonRotz'"
            << exit(FatalError);
    }
    else
    {
        Info<< "penetrationCalcMethod " << penetrationCalcMethod_
            << endl;
    }

}


template<class CloudType>
Foam::ImposedVelocityDragForce<CloudType>::ImposedVelocityDragForce
(
    const ImposedVelocityDragForce<CloudType>& df
)
:
    ParticleForce<CloudType>(df),
    Us_(df.Us_),
  //  Ctb_(df.Ctb_),
  //  nOfBreakupLen_(df.nOfBreakupLen_),
    firstTimeStep_(df.firstTimeStep_),
    disAcct_(df.disAcct_),
    liquids_
    (
        df.owner().db().template lookupObject<SLGThermo>("SLGThermo").liquids()
    ),
    penetrationCalcMethod_(df.penetrationCalcMethod_)
    
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ImposedVelocityDragForce<CloudType>::~ImposedVelocityDragForce()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::forceSuSp Foam::ImposedVelocityDragForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{

    scalar age = p.age(); 
    
            
    const CloudType& cdb = ParticleForce<CloudType>::owner(); 
    const label celli = p.cell();
    label holesNumber = cdb.injectors().size();
    
    const scalarField& Y(p.Y());
    scalarField X(liquids_.X(Y));
    scalar pc = cdb.pAmbient();
    scalar rhoa = cdb.rhoAmbient();
   // scalar muc = cdb.muAmbient();   
    
    scalar rhol = liquids_.rho(pc, p.T(), X);
    scalar dn = p.d0();
    scalar Uinj = mag(p.U0());
    
    //Pout << "dn = " << dn << endl;
    //Pout << "Uinj = " << Uinj << ", U = " << mag(p.U()) << endl;

    vector dirInj = p.U()/(mag(p.U()) + SMALL);       
    vector dirU = p.U()/(mag(p.U()) + SMALL);
    vector dirU0 = p.U0()/(mag(p.U0()) + SMALL);
    vector InjPos = p.position0();
    
    scalar thetaHalf = 0.0;

    label injectorI = p.injector();
    //if(holesNumber > 1)
   // {       

        const InjectionModel<CloudType>& refInjectorPlume = cdb.injectors()[injectorI];
        
        if(isA<ConeInjection<CloudType>>(refInjectorPlume))
        {
            const ConeInjection<CloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<CloudType>&>(cdb.injectors()[injectorI]);                       
            dirInj = refConeInjectorPlume.direction().value(0);
            
            InjPos = refConeInjectorPlume.position().value(0);
            
            thetaHalf = degToRad(refConeInjectorPlume.thetaOuter(age, rhol, rhoa));
          //  Pout << "thetaHalf = " << thetaHalf << endl;
            //scalar curTime = cdb.time().value() - age;
            //dn = refConeInjectorPlume.dOuter();
            //Uinj = mag(p.U0());
        }
        
        
        
    //}
    dirInj = dirInj/max(mag(dirInj), VSMALL); 
    
    //vector Uinjt = p.U0() - p.U0() & dirInj * dirInj;
    //vector disUinjt = Uinjt * age; 
    

    
    scalar SOI = refInjectorPlume.timeStart();
    
    scalar penAxial = (p.position() - InjPos) & dirInj;
    
  //  vector pLocWithoutSwirl = disUinjt + 
    vector pLocWithoutSwirl = p.position() ;
    
    scalar penAxialWithoutSwirl = (pLocWithoutSwirl - InjPos) & dirInj;
    
    scalar penRadialWithoutSwirl = mag(pLocWithoutSwirl - InjPos - penAxialWithoutSwirl * dirInj);
   
    scalar rDimless = 0.0;
    
    if (penRadialWithoutSwirl > 0.5 * dn)
     {
       //  rDimless = (penRadialWithoutSwirl) / (penAxialWithoutSwirl * tan(thetaHalf /180 *constant::mathematical::pi) +  0.5 *dn);;
     }
    

    if (penAxialWithoutSwirl < 50 * dn)
    {
        rDimless = 0.0;
    }
     
    if (cdb.time().value() <= SOI or firstTimeStep_)
    {
       // Pout << "YES" <<endl;
        setUs();
        firstTimeStep_ = false;
   }
    //UsOld
/*
    vector injDir =  cdb.injectors()[p.injector()].direction(); 
*/



    //scalar tbu = Ctb_ * ::sqrt(2.0 * rhol/rhoa) * dn / Uinj;
    
    //Pout << "tbu = " << tbu << endl;
    vector UsCell = Us_[celli];
    vector U0 = td.Uc() - UsCell;
    vector dirUs = UsCell/max(mag(UsCell), rootVSmall);
    vector Un = UsCell & dirU * dirU;
    vector dirUn = Un/max(mag(Un), rootVSmall);
    vector Ut = UsCell - Un;
    vector dirUt = Ut/max(mag(Ut), rootVSmall);    

    scalar Re0 = Re / max(mag(p.U() - td.Uc()), rootVSmall) *  mag(p.U() - U0);

    
    scalar sphereDrag = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()));
    scalar sphereDrag0 = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()))/ max(mag(p.U() - td.Uc()), rootVSmall) *  mag(p.U() - U0);
    
    scalar sphereDragt = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()))/ max(mag(p.U() - td.Uc()), rootVSmall) * magSqr(Ut);
    

    //scalar sphereDragt = mass*0.75* CdRe(Re)/ max(mag(p.U() - td.Uc()), rootVSmall) * magSqr(Ut);
    
    scalar sphereDragn = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()))/ max(mag(p.U() - td.Uc()), rootVSmall) * magSqr(Un);
    vector sphereDragnV = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()))/ max(mag(p.U() - td.Uc()), rootVSmall) * (mag(p.U()-Un)*(p.U()-Un) - mag(p.U()- td.Uc())*(p.U()- td.Uc()));

    
    scalar Mair = rhoa * magSqr(Ut);
    scalar Mfuel = p.rho() * magSqr(p.U0());
    
    scalar MRatio = Mair / max(Mfuel, rootVSmall);
    //Pout << "penAxial = " << penAxial<< " dn = " << dn <<endl;
    scalar acct = mass * 2.217 * 1.217 * pow(penAxial, 0.217) * MRatio / max(pow(dn, 1.217), rootVSmall) * magSqr(p.U()) - 2.217 * pow(penAxial, 1.217) * MRatio / max(pow(dn, 1.217), rootVSmall) * 0.5 * mass * mag(p.U()) / age;
    
    rDimless = min(max(rDimless, 0.0), 1.0);
    
   // scalar tbu = Ctb_ * ::sqrt(2.0 * rho/rhoAmbient) * d0 / (magU0+SMALL);

    if(penetrationCalcMethod_ == "Hiroyasu")
    {
        if(p.liquidCore() == 1)
    //if(age < tbu)
        {
        //Pout << "age << tbu" << endl;
            return forceSuSp(Zero, 0.0);
           // return forceSuSp(Zero + sphereDrag0 * Us_ , 0 + sphereDrag - sphereDrag0);
        }
        else
        {    
            scalar hiroyasuAcc = -2.95/4 * pow(sqr(Uinj)/2.0 * p.rho()/rhoa, 0.25) * sqrt(dn) / max(pow(age, 1.5), rootVSmall) * mass ;
            
            scalar Udt = mag(dirU0 - (dirU0 & dirInj) *  dirInj);
            scalar UdtMax = sin(thetaHalf);
            
            scalar Ufactor = sqr((mag(p.U0()) - mag(p.U())) / mag(p.U0()));
          //  scalar Ufactor = 1.0 - tbu / age;
           // scalar Ufactor = (penAxial - Uinj * tbu)/(Uinj * (age - tbu));
            scalar UDimless = Udt / UdtMax;

            UDimless = min(max(UDimless, 0.0), 1.0);
            
            Ufactor = min(max(Ufactor, 0.0), 0.95);
            scalar accRatio = sqr(1.0 - Ufactor * pow(UDimless, 1.5));

            scalar acc =   0.5 * mass / age /accRatio; 
            
            scalar accTanDivNorm = 0.24 / 2.0 * (1 + rhoa / td.rhoc());

            vector parcelUdn = (p.U() & dirInj) * dirInj;
            vector parcelUdt = p.U() - parcelUdn;
            

                
                acc =   0.5 * mass / age * mag(p.U() - Un) / max(mag(p.U()), rootVSmall);
                //return forceSuSp(-acc*td.Uc(), acc);
                return forceSuSp(-acc*td.Uc() + sphereDragt * dirUt, acc);

        }
    }
    else if(penetrationCalcMethod_ == "VonRotz")
    {
        if(p.liquidCore() == 1)
    //if(age < tbu)
        {
        //Pout << "age << tbu" << endl;
            return forceSuSp(Zero, 0.0);
        }
        else
        {     
            scalar acc =   0.44 * mass / age * (dirU & dirInj);          
            return forceSuSp(-acc*td.Uc(), acc);        
        }
    }
    else
    {
        FatalErrorInFunction
            << "penetrationCalcMethod must be either 'Hiroyasu'"
            << " or 'VonRotz'"
            << exit(FatalError);
    }
        
}

template<class CloudType>
void Foam::ImposedVelocityDragForce<CloudType>::setUs() const
{
    Us_ = this->mesh().template lookupObject<volVectorField>("U");
}
// ************************************************************************* //
