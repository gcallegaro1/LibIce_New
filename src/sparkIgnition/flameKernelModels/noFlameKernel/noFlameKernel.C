/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

#include "noFlameKernel.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(noFlameKernel, 0);

    addToRunTimeSelectionTable
    (
        flameKernelModel,
        noFlameKernel,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::noFlameKernel::noFlameKernel
(
	const Time& runTime,
	const label kernelI,
	const dictionary& dict,
	dictionary& dictRestart,
    const ignitionSite& ignSite,
    const scalar& deltaLTherm,
    const scalar& Mac,
    const scalar& uprime,
    const scalar& k,
    const scalar& epsilon,
    const scalar& lTurb,
    const scalar& muu,
    const scalar& rhou,
    const scalar& rhob,
    const scalar& Tu,
    const scalar& Tb,
    const vector& flameKernelU,
    const scalar& Su,
    const scalar& XiEqStar
)
:
    flameKernelModel(runTime, kernelI, dict, dictRestart, ignSite, deltaLTherm, Mac, uprime, k, epsilon, lTurb, muu, rhou, rhob, Tu, Tb, flameKernelU, Su, XiEqStar)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::noFlameKernel::~noFlameKernel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::noFlameKernel::evolve()
{
    //Do nothing

	return;	    
}


// ************************************************************************* //
