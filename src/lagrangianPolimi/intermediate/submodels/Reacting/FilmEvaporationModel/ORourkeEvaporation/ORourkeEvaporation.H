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
    Foam::ORourkeEvaporation

Description
    Liquid evaporation model
    - uses ideal gas assumption

\*---------------------------------------------------------------------------*/

#ifndef ORourkeEvaporation_H
#define ORourkeEvaporation_H

#include "FilmEvaporationModel.H"
#include "liquidMixtureProperties.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                     Class ORourkeEvaporation Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class ORourkeEvaporation
:
    public FilmEvaporationModel<CloudType>
{
protected:

       
    // Protected data

        //- Global liquid properties data
        const liquidMixtureProperties& liquids_;

        //- List of active liquid names
        List<word> activeLiquids_;

        //- Mapping between liquid and carrier species
        List<label> liqToCarrierMap_;

        //- Mapping between local and global liquid species
        List<label> liqToLiqMap_;
        
    // Protected Member Functions
	
        //- Sherwood number as a function of Reynolds and Schmidt numbers
        scalar Sh(const scalar Re, const scalar Sc) const;

        //- Calculate the carrier phase component volume fractions at celli
        tmp<scalarField> calcXc(const label celli) const;


public:

    //- Runtime type information
    TypeName("ORourkeEvaporation");


    // Constructors

        //- Construct from dictionary
        ORourkeEvaporation(const dictionary& dict, CloudType& cloud);

        //- Construct copy
        ORourkeEvaporation(const ORourkeEvaporation<CloudType>& pcm);

        //- Construct and return a clone
        virtual autoPtr<FilmEvaporationModel<CloudType>> clone() const
        {
            return autoPtr<FilmEvaporationModel<CloudType>>
            (
                new ORourkeEvaporation<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~ORourkeEvaporation();


    // Member Functions

        //- Update model
        scalar kw
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;

        //- Update model
        scalar muw
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;

        //- Update model
        scalar nuw
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;

        //- Update model
        scalar nutw
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;

        //- Update model
        scalar mutw
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;

        //- Update model
        /*scalar y
        (
			const label pI,
			const label fI,
            const momentumTransportModel& turbModel
        ) const;*/

        scalar HyCalc
        (
            const scalar Dab,
            const scalar rhoc,
            const scalar kw,
            const scalar nuw,
            const scalar nutw,
            const scalar yPlusF,
            const scalar Cmu
        ) const;
            
        scalar HtCalc
        (

            const scalar rhoc,
            const scalar kappac,
            const scalar Cpc,
            const scalar kw,
            const scalar muw,
            const scalar mutw,
            const scalar yPlusF,
            const scalar Cmu
        ) const;

        scalar HtMassCalc
        (
            const scalar rhoc,
            const scalar kappac,
            const scalar Cpc,
            const scalar MVap,
            const scalar kw,
            const scalar muw,
            const scalar mutw,
            const scalar yPlusF,
            const scalar Cmu
        ) const;

        //- Update model
        virtual void calculate
        (
            const scalar dt,
            const label celli,
            const scalar Re,
            const scalar Pr,
            const scalar d,
            const scalar nu,
            scalar& T,
            const scalar Ts,
            const scalar pc,
            const scalar Tc,
            const scalarField& X,
            scalarField& dMassFilm,
            const bool active,
			const label pI,
			const label fI,
		    const scalar nuT,
        	const scalar nParticle,
    	    const scalar rhoc,
	        const scalar hs,
            scalar& dhsTrans,
            const scalar V,
            bool film
        );
        
        //- Return the enthalpy per unit mass
        virtual scalar dh
        (
            const label idc,
            const label idl,
            const scalar p,
            const scalar T
        ) const;

        //- Return vapourisation temperature
        virtual scalar Tvap(const scalarField& X) const;

        //- Return maximum/limiting temperature
        virtual scalar TMax(const scalar p, const scalarField& X) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "ORourkeEvaporation.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
