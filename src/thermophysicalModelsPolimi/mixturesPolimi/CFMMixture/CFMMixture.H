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
    CFMMixture

Description

SourceFiles
    CFMMixture.C

\*---------------------------------------------------------------------------*/

#ifndef CFMMixture_H
#define CFMMixture_H

#include "basicCombustionMixture.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class EDMinhomogeneousMixture Declaration
\*---------------------------------------------------------------------------*/

template<class ThermoType>
class CFMMixture
:
    public basicCombustionMixture
{


private:

    // Private data

        dictionary speciesDict_;
        
        //- Species data
        PtrList<ThermoType> speciesData_;

        static const int nSpecies_ = 14;
        static const char* specieNames_[14];

        dimensionedScalar stoicRatio_;

        scalar n_;
        scalar m_;

        //Speci Totali

        ThermoType fuel_;
        ThermoType fuelP_;
        ThermoType O2_;
        ThermoType O2P_;
        ThermoType N2_;
        ThermoType CO_;
        ThermoType CO2_;
        ThermoType H2O_;
        ThermoType H2_;
        ThermoType NO_;
        ThermoType OH_;
        ThermoType O_;
        ThermoType H_;
        ThermoType N_;

        mutable ThermoType mixture_;

        volScalarField& Yfuel_;
        volScalarField& YfuelP_;
        volScalarField& Yo2_;
        volScalarField& Yo2P_;
        volScalarField& Yn2_;
        volScalarField& Yco_;
        volScalarField& Yco2_;
        volScalarField& Yh2o_;
        volScalarField& Yh2_;

        volScalarField& Yno_;
        volScalarField& Yoh_;
        volScalarField& Yo_;
        volScalarField& Yh_;
        volScalarField& Yn_;

        //Frazioni massiche della miscela combusta

        const volScalarField& Ytf_;
        const volScalarField& Yto2_;
        const volScalarField& Ytno_;
        const volScalarField& Ytco_;
        const volScalarField& Ytco2_;
        const volScalarField& Yth2o_;
        const volScalarField& Yth2_;
        const volScalarField& Ytn2_;

        const volScalarField& c_;

public:

        static const scalar cMin_;

    //- The type of thermodynamics this mixture is instantiated for
    typedef ThermoType thermoType;

    //- Construct from dictionary and mesh
        CFMMixture(const dictionary&, const fvMesh&, const word&);

    //- Destructor
    virtual ~CFMMixture()
    {}

        //- Return the instantiated type name
        static word typeName()
        {
            return "CFMMixture<" + ThermoType::typeName() + '>';
        }


    // Member functions

        const dimensionedScalar& stoicRatio() const
        {
            return stoicRatio_;
        }

        const ThermoType& mixture(//Specie globali
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar,
                                  const scalar
                                 ) const;

        const ThermoType& cellMixture(const label celli) const
        {

            return  mixture
                    (
                        Yfuel_[celli],
                        YfuelP_[celli],
                        Yo2_[celli],
                        Yo2P_[celli],
                        Yn2_[celli],
                        Yco_[celli],
                        Yco2_[celli],
                        Yh2o_[celli],
                        Yh2_[celli],
                        Yno_[celli],
                        Yoh_[celli],
                        Yo_[celli],
                        Yh_[celli],
                        Yn_[celli]

                        );
        }

        const ThermoType& patchFaceMixture
        (
            const label patchi,
            const label facei
        ) const
        {

          return mixture

              (
                  Yfuel_.boundaryField()[patchi][facei],
                  YfuelP_.boundaryField()[patchi][facei],
                  Yo2_.boundaryField()[patchi][facei],
                  Yo2P_.boundaryField()[patchi][facei],
                  Yn2_.boundaryField()[patchi][facei],
                  Yco_.boundaryField()[patchi][facei],
                  Yco2_.boundaryField()[patchi][facei],
                  Yh2o_.boundaryField()[patchi][facei],
                  Yh2_.boundaryField()[patchi][facei],
                  Yno_.boundaryField()[patchi][facei],
                  Yoh_.boundaryField()[patchi][facei],
                  Yo_.boundaryField()[patchi][facei],
                  Yh_.boundaryField()[patchi][facei],
                  Yn_.boundaryField()[patchi][facei]
              );


        }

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
        // Per specie properties

        //- Return thermo based on index
        const ThermoType& getLocalThermo(const label specieI) const;


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

#ifdef NoRepository
#   include "CFMMixture.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
