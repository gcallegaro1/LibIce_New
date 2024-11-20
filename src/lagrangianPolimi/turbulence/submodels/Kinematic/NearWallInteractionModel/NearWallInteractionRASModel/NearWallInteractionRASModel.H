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

Class
    Foam::NearWallInteractionRASModel

Description
    Base class for particle NearWallInteraction models based on RAS turbulence.

\*---------------------------------------------------------------------------*/

#ifndef NearWallInteractionRASModel_H
#define NearWallInteractionRASModel_H

#include "nearWallDist.H"
#include "NearWallInteractionModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class NearWallInteractionRASModel Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class NearWallInteractionRASModel
:
    public NearWallInteractionModel<CloudType>
{
protected:

    // Protected data

        // Locally cached turbulence fields

            //- Turbulence k
            const volScalarField* kPtr_;

            //- Take ownership of the k field
            mutable bool ownK_;

            //- Turbulence k
            const Foam::FieldField<Foam::fvPatchField, double>* yPtr_;
            
            //- Take ownership of the y field
            mutable bool ownY_;

            //- Turbulent Kynematic viscosity
            const volScalarField* nutPtr_;

            //- Take ownership of the nut field
            mutable bool ownNut_;

            //- Turbulent Dynamic viscosity
            const volScalarField* mutPtr_;

             //- Take ownership of the mut field
            mutable bool ownMut_;  

            //- Kinematic viscosity
            const volScalarField* nuPtr_;

            //- Take ownership of the nu field
            mutable bool ownNu_;

            //- Dynamic viscosity
            const volScalarField* muPtr_;

             //- Take ownership of the mu field
            mutable bool ownMu_; 
       
            //- Dynamic viscosity
            scalar Cmu_;

             //- Take ownership of the mu field
            mutable bool ownCmu_; 

    // Protected Functions

        //- Return the k field from the turbulence model
        tmp<volScalarField> kModel() const;

        //- Return the y boundary field from the turbulence model
        tmp<Foam::FieldField<Foam::fvPatchField, double> > yModel() const;

        //- Return the nut field from the turbulence model
        tmp<volScalarField> nutModel() const;

        //- Return the mut field from the turbulence model
        tmp<volScalarField> mutModel() const;

        //- Return the nu field from the turbulence model
        tmp<volScalarField> nuModel() const;

        //- Return the mu field from the turbulence model
        tmp<volScalarField> muModel() const;

        //- Return the mu field from the turbulence model
        scalar CmuModel() const;

public:

    //- Runtime type information
    TypeName("NearWallInteractionRASModel");


    // Constructors

        //- Construct from components
        NearWallInteractionRASModel(const dictionary& dict, CloudType& owner);

        //- Construct copy
        NearWallInteractionRASModel(const NearWallInteractionRASModel<CloudType>& dm);

        //- Construct and return a clone
        virtual autoPtr<NearWallInteractionModel<CloudType>> clone() const = 0;


    //- Destructor
    virtual ~NearWallInteractionRASModel();


    // Member Functions

        //- Update 
        virtual bool update
        (
        	const scalar Dab,
            const scalar rhoc,
            const scalar kappac,
            const scalar Cpc,
            const scalar MVap,
            const label celli,
            const label pI,
            const label fI,
            scalar& Ht,
            scalar& Hy
        ) = 0;

        //- Cache carrier fields
        virtual void cacheFields(const bool store);


        // I-O

            //- Write
            virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "NearWallInteractionRASModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
