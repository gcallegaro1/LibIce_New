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
#include "Time.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<flameletCombustionModel> flameletCombustionModel::New
(
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl
)
{
    // get model name, but do not register the dictionary
    const word modelType
    (
        IOdictionary
        (
            IOobject
            (
                "chemistryProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        ).lookup("flameletCombustionModel")
    );

    Info<< "Selecting flameletCombustionModel " << modelType << endl;

    meshConstructorTable::iterator cstrIter =
        meshConstructorTablePtr_->find(modelType);

    if (cstrIter == meshConstructorTablePtr_->end())
    {
        FatalErrorIn("flameletCombustionModel::New(const fvMesh&)")
            << "Unknown flameletCombustionModel type " << modelType
            << nl << nl << "Valid flameletCombustionModel types are:" << nl
            << meshConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<flameletCombustionModel>(cstrIter()(modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl));
}


autoPtr<flameletCombustionModel> flameletCombustionModel::New
(
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl,
    const dictionary& dict
)
{

    const word modelType = dict.lookup("flameletCombustionModel");

    Info<< "Selecting flameletCombustionModel " << modelType << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(modelType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn("flameletCombustionModel::New(const fvMesh&, const dictionary&)")
            << "Unknown flameletCombustionModel type " << modelType
            << nl << nl << "Valid flameletCombustionModel types are:" << nl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<flameletCombustionModel>(cstrIter()(modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl, dict));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

