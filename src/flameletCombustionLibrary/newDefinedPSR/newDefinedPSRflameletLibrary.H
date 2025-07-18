/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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
    Foam::scalarDissipationRateModels::Peters

Description
    Scalar dissipation rate obtained from Peters' correlation.

SourceFiles
    Peters.C

\*---------------------------------------------------------------------------*/

#ifndef newDefinedPSRflameletLibrary_H
#define newDefinedPSRflameletLibrary_H

#include "flameletCombustionLibrary.H"
#include "phiEgrBasedFlamelet.H"
#include "tabulation.H"
#include "IFstream.H"
#include "getVirtualSpeciesComposition.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class newDefinedPSRflameletLibrary
:
    public flameletCombustionLibrary, phiEgrBasedFlamelet, tabulation
{
public:
    enum tableVariables {pressure, temperature, equivalenceRatio, egr, progressVariable};
    static const wordList variables_;   // Table variables

    // Field names
    static const word c0Name_;      // minimum progress variable
    static const word cMaxName_;    // maximum progress variable
    static const word cDotName_;    // progress variable rate
    static const word ignDelayName_;    // ignition delay
    static const word CFIgnDelayName_;  // cold flame ignition delay
    static const word pvTimeName_;    // times at iso-pv

private:
    Switch assumeMixingLine_; // Assume mixing line
    Switch includeFuelEvaporation_; // Include fuel evaporation
    scalar TFuelMixingLine_; // Temperature of the mixing line

    wordList outputSpecies_; // Output species
    wordList outputSpeciesNames_; // Output species
    scalarList outputSpeciesW_; // Output species weights

    mutable wordList virtualSpecies_; // Virtual species (VirtualSpecies0, VirtualSpecies1, ...)
    const wordList virtualSpeciesNames_; // Names of the virtual species
    const scalarList virtualSpeciesW_; // Weights of the virtual species
    
    const wordList fuelSpecies_; // Fuel species
    const scalarList fuelComposition_; // Composition of the fuel species [mass]

    mutable labelList fuelIndexes_; // Indexes of the fuel species
    mutable labelList speciesToY_; // Mapping from species to Y field index
    mutable label fuelVirtualIndex_; // Index of the fuel in virtual species
    mutable bool updatedSpeciesAddressing_; // Flag to check if species addressing has been updated
    
    scalar equivMaxForLibrary_; // Maximum equivalence ratio for accessing the library
    scalar equivMinForLibrary_; // Minimum equivalence ratio for accessing the library
    
    Switch pvSourceFromTime_; // Use the time interpolation for the progress variable source computation
    scalar ATOL_; // Relative size of time step for time integration of the progress variable source
    
    void createSpeciesToYAddressing(const PtrList<volScalarField>& Y) const;
    
    //- Construct as copy (not implemented)
    newDefinedPSRflameletLibrary(const newDefinedPSRflameletLibrary&);

    void operator=(const newDefinedPSRflameletLibrary&);

public:

    //- Runtime type information
    TypeName("newDefinedPSR");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        newDefinedPSRflameletLibrary
        (
            dictionary dict, const Time& T
        );


    //- Destructor
        virtual ~newDefinedPSRflameletLibrary();
    
    // Access
        virtual inline const scalarField& cInterval() const
        {
            return range(progressVariable);
        }
        virtual inline const scalarField& phiInterval() const
        {
            return range(equivalenceRatio);
        }
        virtual inline const scalarField& egrInterval() const
        {
            return range(egr);
        }
        virtual inline const scalarField& tInterval() const
        {
            return range(temperature);
        }
        virtual inline const scalarField& pInterval() const
        {
            return range(pressure);
        }
        
        virtual inline const scalarField& zInterval() const
        {
            FatalErrorIn("z is not an input variable of ") << typeName << abort(FatalError); 
            return range(0);
        }
        virtual inline const scalarField& z2Interval() const
        {
            FatalErrorIn("z2 is not an input variable of ") << typeName << abort(FatalError); 
            return range(0);
        }
        virtual inline const scalarField& c2Interval() const
        {
            FatalErrorIn("c2 is not an input variable of ") << typeName << abort(FatalError); 
            return range(0);
        }
        virtual inline const scalarField& ChiInterval() const
        {
            FatalErrorIn("Chi is not an input variable of ") << typeName << abort(FatalError); 
            return range(0);
        }
        
        inline const wordList& outputSpecies() const
        {
            return outputSpecies_;
        }
    
        virtual scalarField outputSpeciesW() const
        {
            return scalarField(outputSpeciesW_);
        }
    
        bool assumeMixingLine() const
        {
            return assumeMixingLine_;
        }
        bool includeFuelEvaporation() const
        {
            return includeFuelEvaporation_;
        }
        scalar TFuelMixingLine() const
        {
            return TFuelMixingLine_;
        }

        virtual Switch limitPVSourceWithDelay() const
        {
            return false;
        }
    
        virtual scalar stoichiometricMixtureFraction1() const
        {
            FatalErrorIn("No stoichiometric mixture fraction 1") << abort(FatalError);
            return 0;
        }
        
        virtual scalar stoichiometricMixtureFraction2() const
        {
            FatalErrorIn("No stoichiometric mixture fraction 1") << abort(FatalError);
            return 0;
        }

        virtual scalar stoichiometricMixtureFraction() const
        {
            return phiEgrBasedFlamelet::stoichiometricMixtureFraction();
        }
        
    // Interpolation
        virtual tmp<volScalarField> pvSource
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            const volScalarField& rho,
            const PtrList<volScalarField>& Y,
            const volScalarField& h,
            volScalarField& Sh
        ) const;

        virtual void RRi
        (
            const scalar& deltaT,    
            volScalarField& pvS,        
            PtrList<volScalarField>& RRi,
            PtrList<volScalarField>& RROi,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            const volScalarField& rho,
            const PtrList<volScalarField>& Y
        ) const; 

        virtual volScalarField pv2Source
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            const volScalarField& cDot,
            volScalarField& Sh
        ) const;

        virtual volScalarField dcdp
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            volScalarField& Sh,
            const volScalarField& pvs
        ) const;

        virtual void updateComposition
        (
            PtrList<volScalarField>& Y,
            PtrList<volScalarField>& Youtput,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p
        ) const;

        virtual tmp<volScalarField> cMax
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            volScalarField& Sh
        ) const;

        virtual tmp<volScalarField> c0
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            volScalarField& Sh
        ) const;

        virtual volScalarField ignDly
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            volScalarField& Sh
        ) const;

        virtual volScalarField dlyFunc
        (
            const scalar& deltaT,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& C,
            const volScalarField& C2,
            const volScalarField& ChiSt,
            const volScalarField& Tu,
            const volScalarField& p,
            volScalarField& Sh
        ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
