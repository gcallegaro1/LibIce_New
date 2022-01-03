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

#include "HiroyasuMZAtomization.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::HiroyasuMZAtomization<CloudType>::HiroyasuMZAtomization
(
    const dictionary& dict,
    CloudType& owner
)
:
    AtomizationModel<CloudType>(dict, owner, typeName),
    aLS_(this->coeffDict().template lookup<scalar>("aLS")),
    bLS_(this->coeffDict().template lookup<scalar>("bLS")),
    cLS_(this->coeffDict().template lookup<scalar>("cLS")),
    dLS_(this->coeffDict().template lookup<scalar>("dLS")),
    eLS_(this->coeffDict().template lookup<scalar>("eLS")),

    aHS_(this->coeffDict().template lookup<scalar>("aHS")),
    bHS_(this->coeffDict().template lookup<scalar>("bHS")),
    cHS_(this->coeffDict().template lookup<scalar>("cHS")),
    dHS_(this->coeffDict().template lookup<scalar>("dHS")),
    eHS_(this->coeffDict().template lookup<scalar>("eHS")),

    dCorrector_(this->coeffDict().template lookup<scalar>("dCorrector")),
    Ctb_(this->coeffDict().template lookup<scalar>("Ctb")),
    
    dormantCore_(this->coeffDict().template lookup<Switch>("dormantCore")),

    dropletDistribution_(this->coeffDict().template lookup<Switch>("dropletDistribution")),
    dropletSizeModel_(this->coeffDict().template lookup<Switch>("dropletSizeModel")),
    VonRotzbreakupTime_(this->coeffDict().template lookup<Switch>("VonRotzbreakupTime")),
    TGas_(900.0),
    CVonRotz_(4.965),
    injectorDirection_(vector::zero),
    sizeDistribution_
    (
        distributionModel::New
        (
            this->coeffDict().subDict("sizeDistribution"), owner.rndGen()
        )
    )

{
    
    if (!VonRotzbreakupTime_)
    {
        Info<< "Caculate breakup time  using Hiroyasu formulation" << endl;
    }
    else
    {
        Info<< "Caculate breakup time  using VonRotz formulation" << endl;
        
        TGas_= readScalar(this->coeffDict(). lookup("TGas"));

        CVonRotz_ = readScalar(this->coeffDict(). lookup("CVonRotz"));
    }
    
}


template<class CloudType>
Foam::HiroyasuMZAtomization<CloudType>::HiroyasuMZAtomization
(
    const HiroyasuMZAtomization<CloudType>& am
)
:
    AtomizationModel<CloudType>(am),

    aLS_(am.aLS_),
    bLS_(am.bLS_),
    cLS_(am.cLS_),
    dLS_(am.dLS_),
    eLS_(am.eLS_),

    aHS_(am.aHS_),
    bHS_(am.bHS_),
    cHS_(am.cHS_),
    dHS_(am.dHS_),
    eHS_(am.eHS_),
 
    dCorrector_(am.dCorrector_),
    Ctb_(am.Ctb_),
    
    dormantCore_(am.dormantCore_),
    
    dropletDistribution_(am.dropletDistribution_),
    dropletSizeModel_(am.dropletSizeModel_),
    VonRotzbreakupTime_(am.VonRotzbreakupTime_),
    
    TGas_(am.TGas_),
    
    CVonRotz_(am.CVonRotz_),
    
    injectorDirection_(am.injectorDirection_),
    sizeDistribution_(am.sizeDistribution_().clone().ptr())

{
    
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::HiroyasuMZAtomization<CloudType>::~HiroyasuMZAtomization()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::scalar Foam::HiroyasuMZAtomization<CloudType>::initLiquidCore() const
{
    return 1.0;
}


template<class CloudType>
bool Foam::HiroyasuMZAtomization<CloudType>::calcChi() const
{
    return false;
}


template<class CloudType>
void Foam::HiroyasuMZAtomization<CloudType>::update
(
    const scalar dt,
    scalar& d,
    scalar& liquidCore,
    scalar& tc,
    scalar& tcRT,
    const scalar rho,
    const scalar mu,
    const scalar sigma,
    const scalar volFlowRate,
    const scalar rhoAv,
    const scalar Urel,
    const vector& pos,
    const vector& injectionPos,
    const scalar& injectorDiameter,
    const vector injectionDirection,
    const scalar coneAngle,
    const scalar pAmbient,
    const scalar chi,
    Random& rndGen,
    const scalar rhoAmbient,
    const scalar muAmbient,
    const scalar d0,
    const vector U0,
    const scalar age
) const
{

    
    
    scalar magU0 = mag(U0);
    scalar tbu = Ctb_ * ::sqrt(2.0 * rho/rhoAmbient) * d0 / (magU0+SMALL); 
    
    vector dirU0 = U0 / max(magU0, VSMALL);
    vector dirInj = injectionDirection / max(mag(injectionDirection), VSMALL);
    scalar Udt = mag(dirU0 - (dirU0 & dirInj) *  dirInj);
    scalar UdtMax = sin(coneAngle);
    scalar UDimless = Udt / UdtMax;
    UDimless = min(max(UDimless, 0.0), 0.99);
    scalar UDivUMax = sqr(1.0 - 0.25 * pow(UDimless, 1.5));        
    tbu = tbu * UDivUMax;
    //Pout << "tan(coneAngle) = " << max(tan(coneAngle), VSMALL) << endl;
    tbu = tbu / max(tan(coneAngle), VSMALL);
    
    scalar MWAmbient = 28.9;
   
    
    scalar TAmbient = pAmbient * MWAmbient / rhoAmbient / RR;
    tbu = tbu * pow(294 / TAmbient, 0.5);
    
    if(VonRotzbreakupTime_)
    {
        tbu = CVonRotz_ * pow(rho, 0.9773) * pow(d0, 0.79545) / (pow(TGas_, 0.454545) * magU0 * pow (rhoAmbient, 0.35636) + SMALL); 
    }
    
    
    scalar Reat = rho * magU0 * d0 / mu; 
    scalar Weat = rho * sqr(magU0) * d0 / sigma; 
    
  //  if (age > 1.5 * tbu)
 //   {
  //      Pout << "age = " << age << "tbu = " << tbu << endl;
    //    liquidCore = -1.0;
   // }
    if (age > tbu)
    {
        //Pout << "age1 = " << age << "tbu1 = " << tbu << endl;
        liquidCore = 0.0;
        
        scalar ddnLS = aLS_ * pow(Reat, bLS_) * pow(Weat, cLS_) * pow(mu/muAmbient, dLS_) * pow(rho/rhoAmbient, eLS_); 
        scalar ddnHS = aHS_ * pow(Reat, bHS_) * pow(Weat, cHS_) * pow(mu/muAmbient, dHS_) * pow(rho/rhoAmbient, eHS_); 
        
        scalar ddnMax = dCorrector_ * max(ddnLS, ddnHS); 
        
        
        
        
        if(dropletSizeModel_)
        {
            
            if(!dropletDistribution_)
            {
                d = d0 * ddnMax; 
            }
            else
            {
               // scalar minValueByDPowN = pow(1.0e-6/d, 3.0);
               // scalar K = 1 - exp(- pow(d0/d, 3.0) + minValueByDPowN);
               // scalar y = rndGen.sample01<scalar>();
               // d = d * pow(minValueByDPowN - log(1 - K*y), 1/3.0);
                d = d0 * ddnMax; 
                scalar minValue = 1.0e-6;
                scalar x = exp(-sqr(UDimless)/ 2.0 / 0.2); // sqrt(2.0 * constant::mathematical::pi);

                // Note: numerical approximation of the inverse function yields slight
                //       inaccuracies
                
                d = min(max(x*d, minValue), d);
            }
        }
        else
        {
            sizeDistribution_->sample();
        }
        
       
  
    }
    

}


// ************************************************************************* //
