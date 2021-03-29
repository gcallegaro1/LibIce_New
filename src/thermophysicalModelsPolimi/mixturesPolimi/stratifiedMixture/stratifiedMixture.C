/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    stratifiedMixture

Description

\*---------------------------------------------------------------------------*/

#include "stratifiedMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ThermoType>
const char* stratifiedMixture<ThermoType>::specieNames_[6] = {"uFuel", "bFuel", "uOx", "bOx", "egr", "products"};


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
stratifiedMixture<ThermoType>::stratifiedMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh
)
:
    basicMultiComponentMixture(thermoDict, speciesTable(nSpecies_, specieNames_), mesh),

    stoicRatio_(thermoDict.lookup("stoichiometricAirFuelMassRatio")),

    fuel_(thermoDict.lookup("fuel")),
    oxidant_(thermoDict.lookup("oxidant")),
    burntProducts_(thermoDict.lookup("burntProducts")),

    mixture_("mixture", fuel_),

    uFuel_(Y("uFuel")),
    bFuel_(Y("bFuel")),
    uOx_(Y("uOx")),
    bOx_(Y("bOx")), 
    egr_(Y("egr")),
    products_(Y("products"))

{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::mixture
(
    const scalar uFuel, 
    const scalar bFuel, 
    const scalar uOx, 
    const scalar bOx,
    const scalar egr, 
    const scalar products
) const
{
    
    mixture_ = uFuel/fuel_.W()*fuel_;
    mixture_ += bFuel/fuel_.W()*fuel_;
    mixture_ += uOx/oxidant_.W()*oxidant_;
    mixture_ += bOx/oxidant_.W()*oxidant_;
    mixture_ += egr/burntProducts_.W()*burntProducts_;
    mixture_ += products/burntProducts_.W()*burntProducts_;

    return mixture_;

}

template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::cellMixture(const label celli) const
{
    return mixture
    (
        uFuel_[celli], 
        bFuel_[celli],
        uOx_[celli],
        bOx_[celli],
        egr_[celli],
        products_[celli]
    );
}


template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::patchFaceMixture
(
    const label patchi,
    const label facei
) const
{
    return mixture
    (
        uFuel_.boundaryField()[patchi][facei], 
        bFuel_.boundaryField()[patchi][facei],
        uOx_.boundaryField()[patchi][facei],
        bOx_.boundaryField()[patchi][facei],
        egr_.boundaryField()[patchi][facei],
        products_.boundaryField()[patchi][facei]
    );
}

template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::cellReactants(const label celli) const
{
    if(uFuel_[celli] < 1e-4 && uOx_[celli] < 1e-4)
    {
        return mixture
        (
            0, 
            0,
            1.0 - egr_[celli],
            0,
            egr_[celli],
            0
        );
    }
    else
    {
        return mixture
        (
            uFuel_[celli], 
            0,
            uOx_[celli],
            0,
            (uFuel_[celli]+uOx_[celli])*egr_[celli],
            0
        );
    }
}


template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::patchFaceReactants
(
    const label patchi,
    const label facei
) const
{
    if(uFuel_.boundaryField()[patchi][facei] < 1e-4 && uOx_.boundaryField()[patchi][facei] < 1e-4)
    {
        return mixture
        (
            0, 
            0,
            1.0 - egr_.boundaryField()[patchi][facei],
            0,
            egr_.boundaryField()[patchi][facei],
            0
        );
    }
    else
    {
        return mixture
        (
            uFuel_.boundaryField()[patchi][facei], 
            0,
            uOx_.boundaryField()[patchi][facei],
            0,
            (uFuel_.boundaryField()[patchi][facei] + uOx_.boundaryField()[patchi][facei])*egr_.boundaryField()[patchi][facei],
            0
        );
    }
}


template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::cellProducts(const label celli) const
{
    if(products_[celli] < 1e-6)
    {
        return mixture
        (
            0, 
            0,
            0,
            0,
            0,
            1
        );
    }
    else
    {
        return mixture
        (
            0, 
            bFuel_[celli],
            0,
            bOx_[celli],
            (bFuel_[celli] + bOx_[celli] + products_[celli])*egr_[celli],
            max(products_[celli],0.0)
        );
    }
}


template<class ThermoType>
const ThermoType& stratifiedMixture<ThermoType>::patchFaceProducts
(
    const label patchi,
    const label facei
) const
{
    if(products_.boundaryField()[patchi][facei] < 1e-6)
    {
        return mixture
        (
            0, 
            0,
            0,
            0,
            0,
            1
        );
    }
    else
    {

        return mixture
        (
            0, 
            bFuel_.boundaryField()[patchi][facei],
            0,
            bOx_.boundaryField()[patchi][facei],
            (
                bFuel_.boundaryField()[patchi][facei] 
              + bOx_.boundaryField()[patchi][facei]
              + products_.boundaryField()[patchi][facei]
            )
            *
            egr_.boundaryField()[patchi][facei],
            products_.boundaryField()[patchi][facei]
        );
    
    }

}





template<class ThermoType>
void stratifiedMixture<ThermoType>::read(const dictionary& thermoDict)
{
    stoicRatio_ =
        dimensionedScalar(thermoDict.lookup("stoichiometricAirFuelMassRatio"));

    fuel_ = ThermoType(thermoDict.lookup("fuel"));
    oxidant_ = ThermoType(thermoDict.lookup("oxidant"));
    burntProducts_ = ThermoType(thermoDict.lookup("burntProducts"));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
