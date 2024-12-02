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
#include "scalarIOList.H"
#include "IFstream.H"
#include "flameletCombustionLibraryFunctions.H"

#include <tuple>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class premixedChemicalEquilibriumflameletLibrary
:
    public flameletCombustionLibrary
{

private:

        enum tableVariables {pressure, temperature, equivalenceRatio, egr, progressVariable, tableEnd_};

        static const label nDimensions_;

        fileName masterDir_;
        fileName tableName_;
        fileName libraryPath_;

        // The time of the table
        Time tableTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;

        wordList species_;
        wordList outputSpecies_;
        scalarField speciesW_;
        scalarField outputSpeciesW_;

        scalarField egrInterval_;
        scalarField phiInterval_;
        scalarField tInterval_;
        scalarField pInterval_;
        scalarField cInterval_;

        label nEgrIntervals_;
        label nPhiIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label nCIntervals_;

        scalar pvMin_;
        scalar pvMax_;

        scalar egrMin_;
        scalar egrMax_;

        scalar phiMin_;
        scalar phiMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        Switch useChemicalEquilibrium_;

        word egrFieldName_;         //- Name of the EGR field

        scalar alphaSt_;
        scalar equivMaxForLibrary_;
        scalar equivMinForLibrary_;

        volScalarField* const alphaPtr_;
        volScalarField* const phiPtr_;
        volScalarField* const ZstPtr_;
        volScalarField* const egrStarPtr_;

        PtrList<scalarIOList> tableDataEq_;
        PtrList<scalarIOList> tableDataAdf_;

        scalarIOList c0_;
        scalarIOList cMax_;

        PtrList<scalarField> dataIntervals_;

        mutable bool updatedSpeciesAddressing_;
        mutable labelList speciesToY_;

        scalar cThreshold_;

        //- Construct as copy (not implemented)
        premixedChemicalEquilibriumflameletLibrary(const premixedChemicalEquilibriumflameletLibrary&);

        void operator=(const premixedChemicalEquilibriumflameletLibrary&);

        scalar multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label iegrPrev,
            label iegrNext,
            label iphiPrev,
            label iphiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar phi,
            scalar egr,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalarField multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label iegrPrev,
            label iegrNext,
            label iphiPrev,
            label iphiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar phi,
            scalar egr,
            scalar c,
            const PtrList<scalarIOList>& dataFields
        ) const;

        const std::tuple<scalarList,List<labelList>> computeWeightsAndNodes
        (
            const labelList& lowerLims,
            const labelList& higherLims,
            const scalarList& queryPoint
        ) const;

        inline label getTableFullIndex
        (
            label pIndex,
            label tIndex,
            label phiIndex,
            label egrIndex,
            label cIndex
        ) const
        {
            label fullI = cIndex + nCIntervals_*(egrIndex + nEgrIntervals_*(phiIndex + nPhiIntervals_*(tIndex + nTIntervals_*(pIndex))));
            return fullI;
        }


        inline label getTableFullIndex
        (
            labelList index
        ) const
        {
            // TODO: full extension to n-dimensionality
            labelList nIntervals(nDimensions_);
            nIntervals[tableVariables::pressure] = nPIntervals_;
            nIntervals[tableVariables::temperature] = nTIntervals_;
            nIntervals[tableVariables::equivalenceRatio] = nPhiIntervals_;
            nIntervals[tableVariables::egr] = nEgrIntervals_;
            nIntervals[tableVariables::progressVariable] = nCIntervals_;
            
            // Backwards looping over variables
            label fullI = 0;    // THIS MUST START FROM 0: first looping variable sees not shift, all the others impose the shift
            forAll(nIntervals, ii)
            {
                fullI = fullI*nIntervals[ii] + index[ii];
            }
            return fullI;
        }

        void createSpeciesToYAddressing(const PtrList<volScalarField>& Y) const;

        void updateZst(const volScalarField&) const;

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


    virtual inline const scalarField& cInterval() const
    {
        return cInterval_;
    }
    virtual inline const scalarField& phiInterval() const
    {
        return phiInterval_;
    }
    virtual inline const scalarField& egrInterval() const
    {
        return egrInterval_;
    }
    virtual inline const scalarField& tInterval() const
    {
        return tInterval_;
    }
    virtual inline const scalarField& pInterval() const
    {
        return pInterval_;
    }


    const wordList& outputSpecies() const
    {
        return outputSpecies_;
    }

    scalarField outputSpeciesW() const
    {
        return outputSpeciesW_;
    }

    scalar alphaSt() const
    {
        return alphaSt_;
    }

    const volScalarField& phi() const
    {
        return *phiPtr_;
    }

    const volScalarField& alpha() const
    {
        return *alphaPtr_;
    }

    const volScalarField& Zst() const
    {
        return *ZstPtr_;
    }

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

    // Not used variables
    virtual inline const scalarField& zInterval() const
    {
        FatalErrorIn("z variables not an input variable of the tabulation.") << abort(FatalError);        
    }
    virtual inline const scalarField& z2Interval() const
    {
        FatalErrorIn("z2 variables not an input variable of the tabulation.") << abort(FatalError);
    }
    virtual inline const scalarField& c2Interval() const
    {
        FatalErrorIn("c2 variables not an input variable of the tabulation.") << abort(FatalError);
    }
    virtual inline const scalarField& ChiInterval() const
    {
        FatalErrorIn("Chi variables not an input variable of the tabulation.") << abort(FatalError);
    }
    bool includeFuelEvaporation() const
    {
        return false;
    }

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

    bool assumeMixingLine() const
    {
        return false;
    }

    scalar TFuelMixingLine() const
    {
        FatalErrorIn("Mixing line not used.") << abort(FatalError);
    }

    virtual Switch rhoInPvSource() const
    {
        return false;
    }

    virtual scalar stoichiometricMixtureFraction() const
    {
        Info << typeName << "::stoichiometricMixtureFraction(): Warning - Returning stoichiometric mixture fraction at 0% EGR" << endl;
        return 1./(1. + alphaSt());
    }

    virtual scalar stoichiometricMixtureFraction1() const
    {
        FatalErrorIn("No stoichiometric mixture fraction 1") << abort(FatalError);
    }

    virtual scalar stoichiometricMixtureFraction2() const
    {
        FatalErrorIn("No stoichiometric mixture fraction 2") << abort(FatalError);
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
