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
    EDMinhomogeneousMixture

Description

SourceFiles
    EDMinhomogeneousMixture.C

\*---------------------------------------------------------------------------*/

#ifndef EDMinhomogeneousMixture_H
#define EDMinhomogeneousMixture_H

#include "basicMultiComponentMixture.H"
#include "HashPtrTable.H"



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class EDMinhomogeneousMixture Declaration
\*---------------------------------------------------------------------------*/

template<class ThermoType>
class EDMinhomogeneousMixture
:
    public basicMultiComponentMixture
{
    // Private data

        dictionary speciesDict_;
        
        static const int nSpecies_ = 13;
        static const char* specieNames_[13];

        dimensionedScalar stoicRatio_;

        ThermoType fuel_;
        ThermoType ox_;
        ThermoType egr_;
        
        ThermoType O2_;
        ThermoType N2_;
        ThermoType H2_;
        ThermoType NO_;
        ThermoType OH_;
        ThermoType O_;
        ThermoType H_;
        ThermoType CO2_;
        ThermoType CO_;    
        ThermoType H2O_;
        
        ThermoType products_;
              
        mutable ThermoType diffusive_;      
        mutable ThermoType mixture_;
               
        volScalarField& Yfuel_;
        volScalarField& Yox_;
        volScalarField& Yegr_;
        
        volScalarField& YO2_;
        volScalarField& YN2_;
        volScalarField& YH2_;
        volScalarField& YNO_;
        volScalarField& YOH_;
        volScalarField& YO_;
        volScalarField& YH_;
        volScalarField& YCO2_;
        volScalarField& YCO_;
        volScalarField& YH2O_;

        //const volScalarField& burntProducts_;
        const volScalarField& burntProducts_;
        const volScalarField& Ytf_;
        
        
public:

    //- The type of thermodynamics this mixture is instantiated for
    typedef ThermoType thermoType;
    
    //- Construct from dictionary and mesh
        EDMinhomogeneousMixture(const dictionary&, const fvMesh&);


    // Member functions

        const dimensionedScalar& stoicRatio() const
        {
            return stoicRatio_;
        }
        
        const ThermoType& diffusive
        (
            const scalar Ytf,
            const scalar egr
        ) const;

        const ThermoType& mixture(const scalar,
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
                                  const scalar  ) const;

        const ThermoType& cellMixture(const label celli) const
        {
            return  mixture
                    (
                        Yfuel_[celli],
                        Yox_[celli],
                        Yegr_[celli],
                        YO2_[celli],
                        YN2_[celli],
                        YH2_[celli],
                        YNO_[celli],
                        YOH_[celli],
                        YO_[celli],
                        YH_[celli],
                        YCO2_[celli],
                        YCO_[celli],
                        YH2O_[celli]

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
                Yox_.boundaryField()[patchi][facei],
                Yegr_.boundaryField()[patchi][facei],
                YO2_.boundaryField()[patchi][facei],
                YN2_.boundaryField()[patchi][facei],
                YH2_.boundaryField()[patchi][facei],
                YNO_.boundaryField()[patchi][facei],
                YOH_.boundaryField()[patchi][facei],
                YO_.boundaryField()[patchi][facei],
                YH_.boundaryField()[patchi][facei],
                YCO2_.boundaryField()[patchi][facei],
                YCO_.boundaryField()[patchi][facei],
                YH2O_.boundaryField()[patchi][facei]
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


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

#ifdef NoRepository
#   include "EDMinhomogeneousMixture.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
