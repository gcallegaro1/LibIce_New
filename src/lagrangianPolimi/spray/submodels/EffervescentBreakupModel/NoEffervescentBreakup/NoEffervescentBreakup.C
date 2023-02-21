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

#include "NoEffervescentBreakup.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NoEffervescentBreakup<CloudType>::NoEffervescentBreakup
(
    const dictionary&,
    CloudType& owner
)
:
EffervescentBreakupModel<CloudType>(owner)
{}



template<class CloudType>
Foam::NoEffervescentBreakup<CloudType>::NoEffervescentBreakup(const NoEffervescentBreakup<CloudType>& bum)
:
EffervescentBreakupModel<CloudType>(bum)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NoEffervescentBreakup<CloudType>::~NoEffervescentBreakup()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
bool Foam::NoEffervescentBreakup<CloudType>::active() const
{
    return false;
}


template<class CloudType>
bool Foam::NoEffervescentBreakup<CloudType>::update
(
		const scalar dt,
		scalar& d,
		scalar& tcEb,
		scalar& nParticle,
		const scalar d0,
		const scalar rho,
		const scalar mu,
		const scalar sigma,
		vector& U,
		const scalar rhoc,
		const scalar muc,
		const scalar& injectorDiameter,
		const scalar pAmbient,
		Random& rndGen,
		const scalar rhoAmbient,
		const scalar muAmbient,
		const scalar Usound,
		scalar& Ri,
		vector& Ur,
		scalar& kbt,
		scalar& Vo,
		const scalar pSatu,
		const scalar rhoGi,
		const scalar rhoGo,
		const scalar eta0,
		scalar& Ro
)
{
    return false;
}


// ************************************************************************* //
