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

#include "error.H"

#include "flameKernelModel.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(flameKernelModel, 0);
    defineRunTimeSelectionTable(flameKernelModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::flameKernelModel::flameKernelModel
(
    const Time& runTime,
    const dictionary& dict,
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
    runTime_(runTime),
    dict_(dict),
    ignSite_(ignSite),   
    nSubCycles_(100),
    tIgnition_(ignSite_.time()),
	flameRadius_(readScalar(dict.lookup("flameKernelInitialRadius"))),
	flameRadiusOld_(flameRadius_),
	drdt_(0.0),
	drdtSub_(0.0),
    deltaLTherm_(deltaLTherm),
    Mac_(Mac),
    uprime_(uprime),
    k_(k),
    epsilon_(epsilon),
    lTurb_(lTurb),
    muu_(muu),
    rhou_(rhou),
    rhob_(rhob),
    Tu_(Tu),
    Tb_(Tb),
    flameKernelU_(flameKernelU),
    Su_(Su),
    XiEqStar_(XiEqStar)
{
    //- Do nothing
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::flameKernelModel::~flameKernelModel()
{}


// ************************************************************************* //
