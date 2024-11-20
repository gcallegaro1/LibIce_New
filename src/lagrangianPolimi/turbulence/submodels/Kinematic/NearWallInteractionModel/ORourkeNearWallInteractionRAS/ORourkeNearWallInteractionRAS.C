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

#include "ORourkeNearWallInteractionRAS.H"
#include "demandDrivenData.H"
#include "fvcGrad.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeNearWallInteractionRAS<CloudType>::ORourkeNearWallInteractionRAS
(
    const dictionary& dict,
    CloudType& owner
)
:
    NearWallInteractionRASModel<CloudType>(dict, owner)
{}


template<class CloudType>
Foam::ORourkeNearWallInteractionRAS<CloudType>::ORourkeNearWallInteractionRAS
(
    const ORourkeNearWallInteractionRAS<CloudType>& dm
)
:
    NearWallInteractionRASModel<CloudType>(dm)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeNearWallInteractionRAS<CloudType>::~ORourkeNearWallInteractionRAS()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
bool Foam::ORourkeNearWallInteractionRAS<CloudType>::update
(
	const scalar Dab,
    const scalar rhoc,
    const scalar kappac,
    const scalar Cpc,
    const scalar MVap,
    const label celli,
    const label pI,
    const label fI,
    scalar& Ht,
    scalar& Hy
)
{
    const scalar Cmu = this->Cmu_;

    const scalar k = this->kPtr_->primitiveField()[celli];

    const scalar nut = this->nutPtr_->primitiveField()[celli];

    const scalar mut = this->mutPtr_->primitiveField()[celli];

    const scalar nu = this->nuPtr_->primitiveField()[celli];

    const scalar mu = this->muPtr_->primitiveField()[celli];

    const scalar y = (*(this->yPtr_))[pI][fI];

    const scalar yPlus = pow025(Cmu)*y*sqrt(k)/nu;

    //Prandtl numbers
    const scalar Pr = mu*Cpc/(kappac + rootVSmall); // Laminar
    const scalar PrT = mut*Cpc/(kappac + rootVSmall); // Turbulent
    
    //Schmidt numbers
    const scalar Sc = nu/(Dab + rootVSmall); // Laminar
    const scalar ScT = nut/(Dab + rootVSmall); // Turbulent

    const scalar yPlusCrit = 11.05;
    
    const scalar num = rhoc*pow025(Cmu)*sqrt(k);
    
    const scalar deny = yPlus*Sc;
    const scalar dent = yPlus*Pr;

    const scalar MVapAd = MVap/(num + rootVSmall);
    const scalar yRatio = yPlus/yPlusCrit;

    if (MVap == 0)
    {
        if (yPlus > yPlusCrit)
        {
            Ht = Cpc*num/(dent/yRatio + PrT/0.433*log(yRatio));
            Hy = num/(deny/yRatio + ScT/0.433*log(yRatio));
        }
        else
        {
            Ht = Cpc*num/dent;
            Hy = num/deny;
        }        
    }
    else
    {
        if (yPlus > yPlusCrit)
        {
            scalar yRatioExp = MVapAd*PrT/0.433;
            Ht = Cpc*MVap/(exp(yPlusCrit*MVapAd*Pr)*Foam::pow(yRatio,yRatioExp) - 1);
            Hy = num/(deny/yRatio + ScT/0.433*log(yRatio));
        }
        else
        {
            Ht = Cpc*MVap/(exp(yPlus*MVapAd*Pr) - 1);
            Hy = num/deny;
        }
    }
    return true;
}


// ************************************************************************* //
