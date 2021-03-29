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

#include "flameletInteractionModel.H"
#include "fvMesh.H"
#include "Time.H"
#include "flameletCombustionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<flameletInteractionModel> flameletInteractionModel::New
(
    const dictionary& dict,
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
    const PtrList<volScalarField>& Fi,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const scalar& stoichiometricMixtureFraction
)
{
    // get model name, but do not register the dictionary
/*
    const word modelType
    (
        IOdictionary
        (
            IOobject
            (
                "chemistryProperties",
                rho.mesh().time().constant(),
                rho.mesh(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        ).lookup("flameletInteractionModel")
    );
*/

    const word modelType(
    dict.lookup("flameletInteractionModel"));

    Info<< "Selecting flameletInteractionModel " << modelType << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(modelType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn("flameletInteractionModel::New(const fvMesh&)")
            << "Unknown flameletInteractionModel type " << modelType
            << nl << nl << "Valid flameletInteractionModel types are:" << nl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<flameletInteractionModel>(cstrIter()(dict, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction));
}


} // End namespace Foam

// ************************************************************************* //

