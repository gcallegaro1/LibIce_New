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
    Foam::flameletCombustionLibrary::premixedChemicalEquilibriumflameletLibrary

Description
    Tabulation of chemical composition at adiabatic flame temperature or equilibrium 
    of reactants (unburnt mixture) and products (burnt mixture) in premixed combustion.
    Tabulation with respect to:
        p, Tu, phi, egr, c (0,1)

SourceFiles
    premixedChemicalEquilibriumflameletLibrary.C

\*---------------------------------------------------------------------------*/

#ifndef premixedChemicalEquilibriumflameletLibrary_H
#define premixedChemicalEquilibriumflameletLibrary_H

#include "flameletCombustionLibrary.H"
#include "phiEgrBasedFlamelet.H"
#include "tabulation.H"
#include "volFieldsFwd.H"

#include <tuple>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class premixedChemicalEquilibriumflameletLibrary
:
    public flameletCombustionLibrary, phiEgrBasedFlamelet, tabulation
{

public:
    enum tableVariables {pressure, temperature, equivalenceRatio, egr, progressVariable};
    static const wordList variables_;

    static const word c0Name_; // Name of the c0 field
    static const word cMaxName_; // Name of the cMax field
private:

        wordList species_; // Species
        scalarField speciesW_; // Molar mass of species
    
        Switch useChemicalEquilibrium_; // Use chemical equilibrium or adiabatic flame temperature

        wordList tableFieldsEq_; // Fields for equilibrium
        wordList tableFieldsAdf_; // Fields for adiabatic flame temperature

        mutable bool updatedSpeciesAddressing_; // Flag to check if the species addressing has been updated
        mutable labelList speciesToY_; // Addressing of species mass fractions

        scalar cThreshold_; // Threshold for the progress variable to use equilibrium or adiabatic flame temperature

        //- Construct as copy (not implemented)
        premixedChemicalEquilibriumflameletLibrary(const premixedChemicalEquilibriumflameletLibrary&);

        void operator=(const premixedChemicalEquilibriumflameletLibrary&);

        void createSpeciesToYAddressing(const PtrList<volScalarField>& Y) const;

public:

    //- Runtime type information
    TypeName("premixedChemicalEquilibrium");

    // Constructors

        //- Construct from dictionary and time
        premixedChemicalEquilibriumflameletLibrary
        (
            dictionary dict, const Time& T
        );

    //- Destructor
        ~premixedChemicalEquilibriumflameletLibrary();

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

        const wordList& species() const
        {
            return species_;
        }

        const wordList& tableFieldsEq() const
        {
            return tableFieldsEq_;
        }

        const wordList& tableFieldsAdf() const
        {
            return tableFieldsAdf_;
        }

        const wordList& outputSpecies() const
        {
            return species_; // No distinction for this class
        }

        scalarField outputSpeciesW() const
        {
            return speciesW_; // No distinction for this class
        }
        bool assumeMixingLine() const
        {
            return false;
        }

        scalar TFuelMixingLine() const
        {
            FatalErrorIn("Mixing line not used.") << abort(FatalError);
            return 0;
        }

        virtual Switch rhoInPvSource() const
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
            FatalErrorIn("No stoichiometric mixture fraction 2") << abort(FatalError);
            return 0;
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

        bool includeFuelEvaporation() const
        {
            return false;
        }

        virtual scalar stoichiometricMixtureFraction() const
        {
            return phiEgrBasedFlamelet::stoichiometricMixtureFraction();
        }

    // Interpolation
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
