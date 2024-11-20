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
    Foam::NoNearWallInteraction

Description
    Place holder for 'none' option

\*---------------------------------------------------------------------------*/

#ifndef NoNearWallInteraction_H
#define NoNearWallInteraction_H

#include "NearWallInteractionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class NoNearWallInteraction Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class NoNearWallInteraction
:
    public NearWallInteractionModel<CloudType>
{
public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from components
        NoNearWallInteraction(const dictionary& dict, CloudType& owner);

        //- Construct copy
        NoNearWallInteraction(const NoNearWallInteraction<CloudType>& dm);

        //- Construct and return a clone
        virtual autoPtr<NearWallInteractionModel<CloudType>> clone() const
        {
            return autoPtr<NearWallInteractionModel<CloudType>>
            (
                new NoNearWallInteraction<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~NoNearWallInteraction();


    // Member Functions

        //- Flag to indicate whether model activates injection model
        virtual bool active() const;

        //- Update (disperse particles)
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
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "NoNearWallInteraction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
