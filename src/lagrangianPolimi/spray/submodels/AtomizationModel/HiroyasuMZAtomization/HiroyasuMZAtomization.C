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

    Ctb_(this->coeffDict().template lookup<scalar>("Ctb")),
    
    dormantCore_(this->coeffDict().template lookup<Switch>("dormantCore")),

    radialDropletDistribution_(this->coeffDict().template lookup<Switch>("radialDropletDistribution")),
    
    shapeFactor_(this->coeffDict().template lookup<Switch>("shapeFactor")),
    
    cSigma_(this->coeffDict().template lookup<Switch>("cSigma"))
    
{}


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

    Ctb_(am.Ctb_),
    
    dormantCore_(am.dormantCore_),
    
    radialDropletDistribution_(am.radialDropletDistribution_),
    
    shapeFactor_(am.shapeFactor_),
    
    cSigma_(am.cSigma_)

{}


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
    const scalar rho,
    const scalar mu,
    const scalar sigma,
    const scalar volFlowRate,
    const scalar rhoAv,
    const scalar Urel,
    const vector& pos,
    const vector& injectionPos,
    const scalar& injectorDiameter,
    const vector& injectorDirection,
    const scalar& injectorOuterAngle,
    const scalar pAmbient,
    const scalar chi,
    Random& rndGen,
    const scalar rhoAmbient,
    const scalar muAmbient,
    const scalar d0,
    const scalar magU0,
    const scalar age,
    const vector& Udrop
) const
{

    scalar tbu = Ctb_ * ::sqrt(2.0 * rho/rhoAmbient) * d0 / (magU0+SMALL);    
    
    scalar Reat = rho * magU0 * d0 / mu; 
    scalar Weat = rho * sqr(magU0) * d0 / sigma; 

    if (age > tbu)
    {
        liquidCore = 0.0;
        
        scalar ddnLS = aLS_ * pow(Reat, bLS_) * pow(Weat, cLS_) * pow(mu/muAmbient, dLS_) * pow(rho/rhoAmbient, eLS_); 
        scalar ddnHS = aHS_ * pow(Reat, bHS_) * pow(Weat, cHS_) * pow(mu/muAmbient, dHS_) * pow(rho/rhoAmbient, eHS_); 
        
        scalar ddnMax = max(ddnLS, ddnHS); 

        if(!radialDropletDistribution_)
        {            
            d = d0 * ddnMax; 
        }
        else
        {
            scalar cosPhi = Udrop/(mag(Udrop) + SMALL) & injectorDirection/(mag(injectorDirection) + SMALL);
            
            scalar sinPhi = ::sqrt(1.0 - sqr(cosPhi));

            sinPhi /= sin(injectorOuterAngle);
            
            //Pout << "sinPhi = " << sinPhi <<  endl;
                        
            scalar smd = d0*ddnMax;
            
            scalar sigmaDev = cSigma_ * smd;
            
            scalar x = shapeFactor_ * (1.0 - sinPhi) * smd;
                        
            scalar f =  1.0 
                        / 
                        (
                            sigmaDev * ::sqrt(2.0 * constant::mathematical::pi)
                        ) 
                        * 
                        ::exp
                        (
                            -1.0/2.0 
                            * 
                            sqr((x - smd) / sigmaDev)
                        );

            d = f*smd;
            
            //scalar sinPhi = ::sqrt(1-);
        }
    }
}


// ************************************************************************* //
