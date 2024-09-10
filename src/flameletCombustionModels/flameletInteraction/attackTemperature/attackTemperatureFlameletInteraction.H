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
    Foam::attackTemperatureFlameletInteraction

Description

SourceFiles
    attackTemperatureFlameletInteractionI.H
    attackTemperatureFlameletInteraction.C

\*---------------------------------------------------------------------------*/

#ifndef attackTemperatureFlameletInteraction_H
#define attackTemperatureFlameletInteraction_H

#include "flameletInteractionModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

class flameletCombustionModel;

/*---------------------------------------------------------------------------*\
                      Class attackTemperatureFlameletInteraction Declaration
\*---------------------------------------------------------------------------*/

class attackTemperatureFlameletInteraction
:
    public flameletInteractionModel
{

private:

    simpleMatrix<scalar> Q_;
    simpleMatrix<scalar> tau_;
    scalar Cmix_;
    Switch noInteractionInSameInjection_;

public:

    //- Runtime type information
    TypeName("attackTemperature");

    // Constructors

        //- Construct null from mesh
        attackTemperatureFlameletInteraction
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
        virtual ~attackTemperatureFlameletInteraction();


    // Member Functions

        const simpleMatrix<scalar>& Q() const
        {
            return Q_;
        }

        void computeInteraction
        (
            const volScalarField& k, 
            const volScalarField& epsilon, 
            const volScalarField& mu, 
            const labelList& flameletInjectorIndexing
        );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

