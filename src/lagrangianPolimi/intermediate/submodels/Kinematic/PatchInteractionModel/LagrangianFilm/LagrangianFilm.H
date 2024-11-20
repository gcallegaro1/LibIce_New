/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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
    Foam::LagrangianFilm

Description
    Simple LagrangianFilm patch interaction model

\*---------------------------------------------------------------------------*/

#ifndef LagrangianFilm_H
#define LagrangianFilm_H

#include "PatchInteractionModel.H"
#include "SLGThermo.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                           Class LagrangianFilm Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class LagrangianFilm
:
    public PatchInteractionModel<CloudType>
{
    // Private Data

		//ln    //- Reference to the cloud thermo package
        const SLGThermo& thermo_;

        //- Mass escape field
        autoPtr<volScalarField> massImpRatePtr_;
        
        //- momentum Source Term
        autoPtr<volVectorField> momImpRatePtr_;

        //- Thermal Energy Source Term
        autoPtr<volScalarField> thermImpRatePtr_;        
        
        //- Old Mass escape field
        autoPtr<volScalarField> oldMassImpRatePtr_;
        
        //- Old momentum Source Term
        autoPtr<volVectorField> oldMomImpRatePtr_;

        //- Old Thermal Energy Source Term
        autoPtr<volScalarField> oldThermImpRatePtr_;     
        
        //- Film height
        autoPtr<volScalarField> heightPtr_; 
        
        bool momentum_;
      
        wordList excludedPatches_;
public:

    //- Runtime type information
    TypeName("LagrangianFilm");


    // Constructors

        //- Construct from dictionary
        LagrangianFilm(const dictionary& dict, CloudType& cloud);

        //- Construct copy
        LagrangianFilm(const LagrangianFilm<CloudType>& pim);

        //- Construct and return a clone
        virtual autoPtr<PatchInteractionModel<CloudType>> clone() const
        {
            return autoPtr<PatchInteractionModel<CloudType>>
            (
                new LagrangianFilm<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~LagrangianFilm();


    // Member Functions
        //- Return access to the mass Impingment rate field
        volScalarField& massImpingementRate();

        //- Return access to the momentum Impingment rate field
        volVectorField& momentumImpingementRate();
        
        //- Return access to the thermal Impingment rate field
        volScalarField& thermalImpingementRate();
                
        //- Return access to the old mass Impingment rate field
        volScalarField& oldMassImpingementRate();

        //- Return access to the old momentum Impingment rate field
        volVectorField& oldMomentumImpingementRate();
        
        //- Return access to the old thermal Impingment rate field
        volScalarField& oldThermalImpingementRate();
        
        //- Return access to the film height
        volScalarField& filmHeight();
        
        virtual bool resetSourceTerms();
        
        virtual bool changeCellFilmCorrection
        (
            typename CloudType::parcelType& p,
            const scalar pIOld,
    		const scalar fIOld
        );
            
        virtual bool correctFilmHeight
        (
			const scalar pI,
			const scalar fI,
			const scalar dhFilm
        );

        virtual scalar mDotImp(const scalar pI,const scalar fI);

        virtual scalar qDotImp(const scalar pI,const scalar fI);

        virtual scalar hFilm(const scalar pI,const scalar fI);

        //- Apply velocity correction
        //  Returns true if particle remains in same cell
        virtual bool correct
        (
            typename CloudType::parcelType& p,
            const polyPatch& pp,
            bool& keepParticle
        );
    


        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "LagrangianFilm.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
