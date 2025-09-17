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
    Foam::ORourkeWallInteraction

Description
    Thermo parcel surface film model.

    Responsible for:
    - injecting parcels from the film model into the cloud, e.g. for dripping
    - parcel interaction with the film, e.g absorb, bounce, splash

    Splash model references:

        Bai and Gosman, `Mathematical modelling of wall films formed by
        impinging sprays', SAE 960626, 1996

        Bai et al, `Modelling of gasoline spray impingement', Atom. Sprays,
        vol 12, pp 1-27, 2002


SourceFiles
    ORourkeWallInteraction.C
    ORourkeWallInteractionI.H

\*---------------------------------------------------------------------------*/

#ifndef ORourkeWallInteraction_H
#define ORourkeWallInteraction_H

#include "LagrangianFilm.H"
#include "SLGThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class ORourkeWallInteraction Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class ORourkeWallInteraction
:
    public LagrangianFilm<CloudType>
{
public:

    // Public data
        //  Interaction type enumerations
        enum splashCriteria
        {
            itMach,
            itWeber
        };

        //- Word descriptions of interaction type names
        static wordList splashCriteriaNames_;


    // Public Member Functions

        // Return interaction type enum from word
        splashCriteria splashCriteriaEnum(const word& it) const;

        // Return word from interaction type enum
        word splashCriteriaStr(const splashCriteria& it) const;

protected:

    // Protected data


        //- Convenience typedef to the cloud's parcel type
        typedef typename CloudType::parcelType parcelType;
        
        //- Interaction type enumeration
        splashCriteria splashCriteria_;

        //- Reference to the cloud random number generator
        Random& rndGen_;

        //- Reference to the cloud thermo package
        const SLGThermo& thermo_;

        // Interaction model data

        //- Splash parcel type label - id assigned to identify parcel for
        //  post-processing. If not specified, defaults to originating cloud
        //  type
        label splashParcelType_;

        //- Number of new parcels resulting from splash event
        label parcelsPerSplash_;

        //- Critical Splash Mach number, reference = 3300
        scalar Ecrit_;

        //- Critical Splash Mach number, reference = 3300
        scalar WeRebound_;

        //- Critical Weber number, reference = 3300
        scalar splashThreshold_;

        //- Mass fraction that goes to secondary droplet during splash, reference = 0.75
        scalar splashFraction_;

        //- Counter for number of new splash parcels
        label nParcelsSplashed_;

        scalar mSplash_;

        //- Counter for number of new splash parcels
        label nParcelsRebound_;

        scalar mRebound_;

    // Protected Member Functions

        //- Return splashed parcel direction
        vector splashDirection
        (
            const vector& tanVec1,
            const vector& tanVec2,
            const vector& nf
        ) const;

        //- Return splash Mach Number
        scalar sqrSplashMachNumber
        (
            parcelType& p,
            const polyPatch& pp,
            const label facei,
            const scalar hFilm
        ) const;

        //- Return splash Mach Number
        scalar weberNumber
        (
            parcelType& p,
            const polyPatch& pp,
            const label facei
        ) const;

        // //- Return splash mass ratio
        // scalar splashMassRatio
        // (
        //     const scalar sqrE
        // ) const;

        // //- Return splash diameter radius
        // scalar splashRadiusRatio
        // (
        //     parcelType& p,
        //     const scalar sqrE
        // ) const;

        // scalar wPrime
        // (
        //     const scalar U0
        // ) const;

        // Interaction models

            //- Absorb parcel into film
            void absorbInteraction
            (
                parcelType& p,
                const polyPatch& pp,
                const label facei,
                const scalar mass,
                bool& keepParticle
            );

            //- Bounce parcel (flip parcel normal velocity)
            void bounceInteraction
            (
                parcelType& p,
                const polyPatch& pp,
                const label facei,
                bool& keepParticle
            );

            //- Bai parcel splash interaction model
            void splashInteraction
            (
                parcelType& p,
                const polyPatch& pp,
                const label facei,
                const scalar sqrE,
                const scalar hFilm,
                const scalar We,
                bool& keepParticle
            );

public:

		//- Runtime type information
		TypeName("ORourkeWallInteraction");


		// Constructors

		    //- Construct from components
		    ORourkeWallInteraction(const dictionary& dict, CloudType& cloud);

		    //- Construct copy
		    ORourkeWallInteraction(const ORourkeWallInteraction<CloudType>& pim);

		    //- Construct and return a clone using supplied owner cloud
		    virtual autoPtr<PatchInteractionModel<CloudType>> clone() const
		    {
		        return autoPtr<PatchInteractionModel<CloudType>>
		        (
		            new ORourkeWallInteraction<CloudType>(*this)
		        );
		    }


		//- Destructor
		virtual ~ORourkeWallInteraction();


		// Member Functions

	    
		        //- Transfer parcel from cloud to surface film
		        //  Returns true if parcel is to be transferred
		        virtual bool correct
		        (
                	parcelType& p,
		            const polyPatch& pp,
		            bool& keepParticle
		        );

                //- Write patch interaction info to stream
                virtual void info(Ostream& os);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "ORourkeWallInteraction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
