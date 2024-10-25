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
    Foam::NoFilmEvaporation

Description
    Dummy phase change model for 'none'

\*---------------------------------------------------------------------------*/

#ifndef NoFilmEvaporation_H
#define NoFilmEvaporation_H

#include "FilmEvaporationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                       Class NoFilmEvaporation Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class NoFilmEvaporation
:
    public FilmEvaporationModel<CloudType>
{
public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from dictionary
        NoFilmEvaporation(const dictionary&, CloudType&);

        //- Construct copy
        NoFilmEvaporation(const NoFilmEvaporation<CloudType>& pcm);

        //- Construct and return a clone
        virtual autoPtr<FilmEvaporationModel<CloudType>> clone() const
        {
            return autoPtr<FilmEvaporationModel<CloudType>>
            (
                new NoFilmEvaporation<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~NoFilmEvaporation();


    // Member Functions

        //- Flag to indicate whether model activates phase change model
        virtual bool active() const;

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
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "NoFilmEvaporation.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
