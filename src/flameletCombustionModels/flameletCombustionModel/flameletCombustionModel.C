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

#include "flameletCombustionModel.H"
#include "fvMesh.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(flameletCombustionModel, 0);
defineRunTimeSelectionTable(flameletCombustionModel, mesh);
defineRunTimeSelectionTable(flameletCombustionModel, dictionary);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flameletCombustionModel::flameletCombustionModel
(
    const word& modelType,
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl
)
:
    regionModel(mesh, "flamelet"+Foam::name(flameletIndex), modelType),
    pAv_(pAv),
    dpdtAv_(dpdtAv),
    flameletIndex_(flameletIndex),
    sdr_(sdr),
    fcl_(fcl)
{
    Info << "Creating flamelet " << flameletIndex << ", index = " << flameletIndex_ << endl;
}


flameletCombustionModel::flameletCombustionModel
(
    const word& modelType,
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl,
    const dictionary& dict
)
:
    regionModel(mesh, "flamelet"+Foam::name(flameletIndex), modelType, dict),
    pAv_(pAv),
    dpdtAv_(dpdtAv),
    flameletIndex_(flameletIndex),
    sdr_(sdr),
    fcl_(fcl)
{
    Info << "Creating flamelet " << flameletIndex << ", index = " << flameletIndex_ << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

flameletCombustionModel::~flameletCombustionModel()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace flameletCombustionModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //
