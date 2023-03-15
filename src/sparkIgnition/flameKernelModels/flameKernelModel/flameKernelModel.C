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
    runTime_(runTime),
    kernelI_(kernelI),
    kernelName_("kernel"+name(kernelI_+1)),
    dict_(dict),
    dictRestart_(dictRestart),
    ignSite_(ignSite),   
    nSubCycles_(100),
    tIgnition_(this->template getKernelProperty<scalar>("tIgnition", ignSite_.time())),
	flameRadius_(this->template getKernelProperty<scalar>("kernelRadius", readScalar(dict.lookup("flameKernelInitialRadius")))),
	flameRadiusOld_(this->template getKernelProperty<scalar>("kernelRadiusOld", flameRadius_)),
	drdt_(this->template getKernelProperty<scalar>("drdt", 0.0)),
	drdtSub_(this->template getKernelProperty<scalar>("drdtSub", 0.0)),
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
    XiEqStar_(XiEqStar),
    setTayIgnition_(this->template getKernelProperty<bool>("setTayIgnition", false))
{
    //- Do nothing   
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::flameKernelModel::~flameKernelModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


template<class Type>
void Foam::flameKernelModel::readKernelProperty
(
    const word& entryName,
    Type& value
) const
{
    if (dictRestart_.found(kernelName_))
    {
        const dictionary& kernelDict_ = dictRestart_.subDict(kernelName_);
        
        kernelDict_.readIfPresent(entryName, value);
    
        Info << "     --> Read from " << kernelName_ << " sub-dict: " << entryName << " = " << value << endl; 
    }
    
    return;
}


template<class Type>
Type Foam::flameKernelModel::getKernelProperty
(
    const word& entryName,
    const Type& defaultValue
) const
{
    Type result = defaultValue;
    readKernelProperty(entryName, result);
    return result;
}


template<class Type>
void Foam::flameKernelModel::writeKernelProperty
(
    const word& entryName,
    const Type& value
)
{   
    if (!dictRestart_.found(kernelName_))
    {
        dictRestart_.add(kernelName_, dictionary());    //- Add empty sub-dictionary 
    }
    
    dictionary& kernelDict_ = dictRestart_.subDict(kernelName_);
        
    kernelDict_.add(entryName, value, true);
    
    //- Too high time-consuming output! Uncomment ONLY for bug fixing.
    //if (runTime_.write())
    //{
    //    Info << "     --> " << entryName << " = " << value << endl;
    //}

	return;    
}


void Foam::flameKernelModel::writeKernelProperties()
{
    //- Write data needed to handle simulation restart

    if (runTime_.write())
    {
        Info << nl << "     --> Writing ignition variables for " << kernelName_ << " sub-model" << nl << endl;
    }
    
    this->writeKernelProperty("tIgnition", tIgnition_);
    this->writeKernelProperty("kernelRadius", flameRadius_);
    this->writeKernelProperty("kernelRadiusOld", flameRadiusOld_);
    this->writeKernelProperty("drdt", drdt_);
    this->writeKernelProperty("drdtSub", drdtSub_);
    this->writeKernelProperty("setTayIgnition", setTayIgnition_);
    
    return;
}


// ************************************************************************* //
