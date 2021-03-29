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

Class
    Foam::flameletInteractionModel

Description

SourceFiles
    flameletInteractionModelI.H
    flameletInteractionModel.C

\*---------------------------------------------------------------------------*/

#ifndef flameletInteractionModel_H
#define flameletInteractionModel_H

#include "runTimeSelectionTables.H"
#include "volFieldsFwd.H"
#include "regionModel.H"
#include "psiReactionThermo.H"
#include "simpleMatrix.H"
#include "flameletCombustionModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

/*---------------------------------------------------------------------------*\
                      Class flameletInteractionModel Declaration
\*---------------------------------------------------------------------------*/


class flameletInteractionModel
{

protected:

    const dictionary& dict_;
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets_;
    const PtrList<volScalarField>& Fi_;
    const volScalarField& rho_;
    const volScalarField& Z_;
    const volScalarField& Z2_;
    const scalar& stoichiometricMixtureFraction_;

public:

    //- Runtime type information
    TypeName("flameletInteractionModel");

    // Declare runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            flameletInteractionModel,
            dictionary,
            (
                const dictionary& dict,
                PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
                const PtrList<volScalarField>& Fi,
                const volScalarField& rho,
                const volScalarField& Z,
                const volScalarField& Z2,
                const scalar& stoichiometricMixtureFraction
            ),
            (dict, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction)
        );


    // Constructors

        //- Construct null from mesh
        flameletInteractionModel
        (
            const dictionary& dict,
            PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
            const PtrList<volScalarField>& Fi,
            const volScalarField& rho,
            const volScalarField& Z,
            const volScalarField& Z2,
            const scalar& stoichiometricMixtureFraction
        );


    // Selectors

        //- Return a reference to the selected flamelet model
        static autoPtr<flameletInteractionModel> New
        (
            const dictionary& dict,
            PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
            const PtrList<volScalarField>& Fi,
            const volScalarField& rho,
            const volScalarField& Z,
            const volScalarField& Z2,
            const scalar& stoichiometricMixtureFraction
        );

        //- Destructor
        virtual ~flameletInteractionModel();


    // Member Functions

        virtual const simpleMatrix<scalar>& Q() const = 0;
        virtual void computeInteraction
        (
            const volScalarField& k, 
            const volScalarField& epsilon,
            const volScalarField& mu, 
            const labelList& flameletInjectorIndexing
        ) = 0;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

