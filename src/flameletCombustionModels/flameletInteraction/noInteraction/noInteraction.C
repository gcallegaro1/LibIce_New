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

#include "noInteraction.H"
#include "fvMesh.H"
#include "flameletCombustionModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(noInteraction, 0);

addToRunTimeSelectionTable
(
    flameletInteractionModel,
    noInteraction,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

noInteraction::noInteraction
(
    const dictionary& dict,
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
    const PtrList<volScalarField>& Fi,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const scalar& stoichiometricMixtureFraction
)
:
    flameletInteractionModel(dict, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction),
    Q_(flamelets.size())
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

noInteraction::~noInteraction()
{}



void noInteraction::computeInteraction
(
    const volScalarField& k, 
    const volScalarField& epsilon, 
    const volScalarField& mu,
    const labelList& flameletInjectorIndexing
)
{
    label nf = flamelets_.size();
    for(label i = 0; i < nf; i++)
    {
        for(label j = 0; j < nf; j++)
        {
            Q_[i][j] = 0.0;
        }
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

