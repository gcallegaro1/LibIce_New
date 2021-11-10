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
    ParticleForce<CloudType>(owner, mesh, dict, typeName, false),
    Ctb_(4.351),
    liquids_
    (
        owner.db().template lookupObject<SLGThermo>("SLGThermo").liquids()
    )

{

    if (dict.found("Ctb"))
    {
        Ctb_ = readScalar(dict.lookup("Ctb")); 
    }

}


template<class CloudType>
Foam::ImposedVelocityDragForce<CloudType>::ImposedVelocityDragForce
(
    const ImposedVelocityDragForce<CloudType>& df
)
:
    ParticleForce<CloudType>(df),
    Ctb_(df.Ctb_),
    liquids_
    (
        df.owner().db().template lookupObject<SLGThermo>("SLGThermo").liquids()
    )
    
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

    label holesNumber = cdb.injectors().size();

    scalar dn = p.d0();
    scalar Uinj = mag(p.U0());
    
    //Pout << "dn = " << dn << endl;
    //Pout << "Uinj = " << Uinj << ", U = " << mag(p.U()) << endl;

    vector dirInj = p.U()/(mag(p.U()) + SMALL);        vector dirU = p.U()/(mag(p.U()) + SMALL);

    
    //if(holesNumber > 1)
    {       

        const InjectionModel<CloudType>& refInjectorPlume = cdb.injectors()[0];
        
        if(isA<ConeInjection<CloudType>>(refInjectorPlume))
        {
            const ConeInjection<CloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<CloudType>&>(cdb.injectors()[0]);                       
            dirInj = refConeInjectorPlume.direction().value(0);
            //scalar curTime = cdb.time().value() - age;
            //dn = refConeInjectorPlume.dOuter();
            //Uinj = mag(p.U0());
        }
    }

/*
    vector injDir =  cdb.injectors()[p.injector()].direction(); 
*/

    const scalarField& Y(p.Y());
    scalarField X(liquids_.X(Y));
    scalar pc = cdb.pAmbient();
    scalar rhoa = cdb.rhoAmbient();
       
    
    scalar rhol = liquids_.rho(pc, p.T(), X);

    scalar tbu = Ctb_ * ::sqrt(2.0 * rhol/rhoa) * dn / Uinj;
    
    //Pout << "tbu = " << tbu << endl;


    //return forceSuSp(Zero, mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d())));
        
    if(p.liquidCore() == 1)
    //if(age < tbu)
    {
        //Pout << "age << tbu" << endl;
        return forceSuSp(Zero, 0.0);
    }
    else
    {     
        //Pout << "age >> tbu" << endl;
        //scalar acc =   0.5 * mass * mag(p.U()) / age;          
        //return forceSuSp(acc*td.Uc(), acc);
        scalar acc =   0.5 * mass / age * (dirU & dirInj);          
        
        return forceSuSp(-acc*td.Uc(), acc);        
    }
}


// ************************************************************************* //
