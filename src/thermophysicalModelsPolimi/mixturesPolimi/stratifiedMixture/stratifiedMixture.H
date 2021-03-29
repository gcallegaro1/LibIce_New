/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    stratifiedMixture

Description

SourceFiles
    stratifiedMixture.C

\*---------------------------------------------------------------------------*/

#ifndef stratifiedMixture_H
#define stratifiedMixture_H

#include "basicMultiComponentMixture.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class stratifiedMixture Declaration
\*---------------------------------------------------------------------------*/

template<class ThermoType>
class stratifiedMixture
:
    public basicMultiComponentMixture
{
    // Private data

        static const int nSpecies_ = 6;
        static const char* specieNames_[6];

        dimensionedScalar stoicRatio_;

        ThermoType fuel_;
        ThermoType oxidant_;
        ThermoType burntProducts_;

        mutable ThermoType mixture_;

        //- Mixture fraction
        volScalarField& uFuel_;

        //- Regress variable
        volScalarField& bFuel_;

        //- Mixture fraction
        volScalarField& uOx_;

        //- Regress variable
        volScalarField& bOx_;

        //- Regress variable
        volScalarField& egr_;

        //- Regress variable
        volScalarField& products_;

        //- Construct as copy (not implemented)
        stratifiedMixture(const stratifiedMixture<ThermoType>&);


public:

    //- The type of thermodynamics this mixture is instantiated for
    typedef ThermoType thermoType;


    // Constructors

        //- Construct from dictionary and mesh
        stratifiedMixture(const dictionary&, const fvMesh&);


    // Member functions

        const dimensionedScalar& stoicRatio() const
        {
            return stoicRatio_;
        }

        const ThermoType& mixture
        (
            const scalar uFuel, 
            const scalar bFuel, 
            const scalar uOx, 
            const scalar bOx,
            const scalar egr, 
            const scalar products
        ) const;

        const ThermoType& cellMixture(const label celli) const;

        const ThermoType& patchFaceMixture
        (
            const label patchi,
            const label facei
        ) const;

        const ThermoType& cellReactants(const label celli) const;

        const ThermoType& patchFaceReactants
        (
            const label patchi,
            const label facei
        ) const;

        const ThermoType& cellProducts(const label celli) const;

        const ThermoType& patchFaceProducts
        (
            const label patchi,
            const label facei
        ) const;

        //- Read dictionary
        void read(const dictionary&);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

#ifdef NoRepository
#   include "stratifiedMixture.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
