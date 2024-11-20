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
    Foam::ORourkeNearWallInteractionRAS

Description
    The velocity is perturbed in the direction of -grad(k), with a
    Gaussian random number distribution with variance sigma.
    where sigma is defined below

\*---------------------------------------------------------------------------*/

#ifndef ORourkeNearWallInteractionRAS_H
#define ORourkeNearWallInteractionRAS_H

#include "NearWallInteractionRASModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class ORourkeNearWallInteractionRAS Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class ORourkeNearWallInteractionRAS
:
    public NearWallInteractionRASModel<CloudType>
{
protected:

    // Protected data

        // Locally cached turbulence fields

public:

    //- Runtime type information
    TypeName("ORourkeNearWallInteractionRAS");


    // Constructors

        //- Construct from components
        ORourkeNearWallInteractionRAS(const dictionary& dict, CloudType& owner);

        //- Construct copy
        ORourkeNearWallInteractionRAS(const ORourkeNearWallInteractionRAS<CloudType>& dm);

        //- Construct and return a clone
        virtual autoPtr<NearWallInteractionModel<CloudType>> clone() const
        {
            return autoPtr<NearWallInteractionModel<CloudType>>
            (
                new ORourkeNearWallInteractionRAS<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~ORourkeNearWallInteractionRAS();


    // Member Functions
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
    #include "ORourkeNearWallInteractionRAS.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
