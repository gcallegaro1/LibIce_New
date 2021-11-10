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

#include "breakupLenghtAtomization.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::breakupLenghtAtomization<CloudType>::breakupLenghtAtomization
(
    const dictionary& dict,
    CloudType& owner
)
:
    AtomizationModel<CloudType>(dict, owner, typeName),
    Cbu_(this->coeffDict().template lookup<scalar>("Cbu")),
    dormantCore_(this->coeffDict().template lookup<Switch>("dormantCore"))    
{}


template<class CloudType>
Foam::breakupLenghtAtomization<CloudType>::breakupLenghtAtomization
(
    const breakupLenghtAtomization<CloudType>& am
)
:
    AtomizationModel<CloudType>(am),
    Cbu_(am.Cbu_),
    dormantCore_(am.dormantCore_)

{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::breakupLenghtAtomization<CloudType>::~breakupLenghtAtomization()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::scalar Foam::breakupLenghtAtomization<CloudType>::initLiquidCore() const
{
    return 1.0;
}


template<class CloudType>
bool Foam::breakupLenghtAtomization<CloudType>::calcChi() const
{
    return false;
}


template<class CloudType>
void Foam::breakupLenghtAtomization<CloudType>::update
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
    const scalar& dInj,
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
    
    scalar lBu = Cbu_ * dInj * sqrt(rho/rhoAmbient);
    
    if(mag(pos - injectionPos) > lBu)
    {
        Pout << "length = " << mag(pos - injectionPos) << ", lbu = " << lBu << ", dInj = " << dInj << ", rho = " << rho << endl;
        liquidCore = 0;
    }
    
/*
    scalar tbu = Ctb_ * ::sqrt(2.0 * rho/rhoAmbient) * d0 / magU0;    
    
    scalar Reat = rho * magU0 * d0 / mu; 
    scalar Weat = rho * sqr(magU0) * d0 / sigma; 

    if (age > tbu)
    {
        liquidCore = 0.0;
        
        scalar ddnLS = aLS_ * pow(Reat, bLS_) * pow(Weat, cLS_) * pow(mu/muAmbient, dLS_) * pow(rho/rhoAmbient, eLS_); 
        scalar ddnHS = aHS_ * pow(Reat, bHS_) * pow(Weat, cHS_) * pow(mu/muAmbient, dHS_) * pow(rho/rhoAmbient, eHS_); 
        
        scalar ddnMax = max(ddnLS, ddnHS); 
        
        d = d0 * ddnMax; 
    }
*/
    
}


// ************************************************************************* //
