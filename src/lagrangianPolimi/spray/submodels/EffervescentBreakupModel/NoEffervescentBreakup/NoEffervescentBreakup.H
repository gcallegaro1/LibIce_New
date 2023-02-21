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
    Foam::NoBreakup

Description
    Dummy breakup model for 'none'

\*---------------------------------------------------------------------------*/

#ifndef NoEffervescentBreakup_H
#define NoEffervescentBreakup_H

#include "EffervescentBreakupModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                       Class NoBreakup Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class NoEffervescentBreakup
:
    public EffervescentBreakupModel<CloudType>
{
public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from dictionary
        NoEffervescentBreakup(const dictionary&, CloudType&);

        //- Construct copy
        NoEffervescentBreakup(const NoEffervescentBreakup<CloudType>& bum);

        //- Construct and return a clone
        virtual autoPtr<EffervescentBreakupModel<CloudType>> clone() const
        {
            return autoPtr<EffervescentBreakupModel<CloudType>>
            (
                new NoEffervescentBreakup<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~NoEffervescentBreakup();


    // Member Functions

        //- Flag to indicate whether model activates break-up model
        virtual bool active() const;

        //- Update the parcel properties
        virtual bool update
        (
    			const scalar dt,
    			scalar& d,
    			scalar& tcEb,
    			scalar& nParticle,
    			const scalar d0,
    			const scalar rho,
    			const scalar mu,
    			const scalar sigma,
    			vector& U,
    			const scalar rhoc,
    			const scalar muc,
    			const scalar& injectorDiameter,
    			const scalar pAmbient,
    			Random& rndGen,
    			const scalar rhoAmbient,
    			const scalar muAmbient,
    			const scalar Usound,
    			scalar& Ri,
    			vector& Ur,
    			scalar& kbt,
    			scalar& Vo,
    			const scalar pSatu,
    			const scalar rhoGi,
    			const scalar rhoGo,
    			const scalar eta0,
    			scalar& Ro
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "NoEffervescentBreakup.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
