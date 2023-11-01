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

#ifndef definedPSRflameletLibraryDualFuel_H
#define definedPSRflameletLibraryDualFuel_H

#include "flameletCombustionLibrary.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "flameletCombustionLibraryFunctions.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class definedPSRflameletLibraryDualFuel
:
    public flameletCombustionLibrary
{

private:

        enum tableVariables {progressVariable, mixtureFraction2, mixtureFraction1, temperature, pressure, tableEnd_};

        static const label nDimensions_;

        dictionary libraryDict_;

        fileName masterDir_;
        word tableName_;

        fileName PSRlibraryPath_;
        fileName PSRTableName_;

        Time PSRTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;
        Switch includeFuelEvaporation_;
        Switch assumeMixingLine_;
        scalar TFuelMixingLine_;
        Switch rhoInPvSource_;

        wordList outputSpecies_;
        
        scalarField zInterval_;
        scalarField zInterval_1;
        scalarField zInterval_2;
        scalarField tInterval_;
        scalarField pInterval_;


        scalar ZMin_1;
        scalar ZMax_1;
        scalar ZMin_2;
        scalar ZMax_2;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        label nSubCycles_;

        scalarField cInterval_;
        scalarField c2Interval_;
        scalarField z2Interval_;
        scalarField z2Interval_1;
        scalarField z2Interval_2;
        scalarField ChiInterval_;

        label nZIntervals_1;
        label nZIntervals_2;
        label nTIntervals_;
        label nPIntervals_;
        label cSize_;

        scalar stoichiometricMixtureFraction_1;
        scalar stoichiometricMixtureFraction_2;

        scalar equivMaxForLibrary_1;
        scalar equivMinForLibrary_1;
        scalar equivMaxForLibrary_2;
        scalar equivMinForLibrary_2;

        PtrList<scalarIOList> tableData_;

        PtrList<scalarField> dataIntervals_;

        Switch logTime_;
        Switch logTemperature_;

        scalar minCForCDot_;

//        Switch useTimeForPVSource_;
        Switch pvSourceFromTime_;

        Switch useNormalizedC_;

        Switch limitIgnitionRange_;
        Switch limitPVSourceWithDelay_;

        scalar minZIgnitionRange_1;
        scalar maxZIgnitionRange_1;
        scalar minZIgnitionRange_2;
        scalar maxZIgnitionRange_2;
        scalar minCOutOfIgnitionRange_;
        scalarField outputSpeciesW_;
        
        scalar ATOL_;

        //- Construct as copy (not implemented)
        definedPSRflameletLibraryDualFuel(const definedPSRflameletLibraryDualFuel&);

        void operator=(const definedPSRflameletLibraryDualFuel&);

        scalar multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar ZFuel1,
            scalar ZFuel2,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalarField multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar ZFuel1,
            scalar ZFuel2,
            scalar c,
            const PtrList<scalarIOList>& dataFields
        ) const;

        scalar interpolateCDot
        (
            label icPrev,
            label icNext,
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar ZFuel1,
            scalar ZFuel2,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalar interpolateCMax
        (
            label icPrev,
            label icNext,
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar ZFuel1,
            scalar ZFuel2,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalar interpolateC0
        (
            label icPrev,
            label icNext,
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar ZFuel1,
            scalar ZFuel2,
            scalar c,
            const scalarIOList& dataField
        ) const;

        label getTableFullIndex
        (
            label ipPrev,
            label itPrev,
            label izPrev1,
            label izPrev2,
            label icPrev
        ) const;

public:

    //- Runtime type information
    TypeName("definedPSRDualFuel");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        definedPSRflameletLibraryDualFuel
        (
            dictionary dict, const Time& T
        );


    //- Destructor
    virtual ~definedPSRflameletLibraryDualFuel();

    virtual inline const scalarField& cInterval() const
    {
        return cInterval_;
    }
    virtual inline const scalarField& zInterval() const
    {
        return zInterval_;
    }                 //    CONTROLLARE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    virtual inline const scalarField& zInterval1() const
    {
        return zInterval_1;
    }
    virtual inline const scalarField& zInterval2() const
    {
        return zInterval_2;
    }
    virtual inline const scalarField& tInterval() const
    {
        return tInterval_;
    }
    virtual inline const scalarField& pInterval() const
    {
        return pInterval_;
    }
     virtual inline const scalarField& z2Interval() const
    {
        return z2Interval_;
    }
    
    virtual inline const scalarField& z2Interval1() const
    {
        return z2Interval_1;
    }
    virtual inline const scalarField& z2Interval2() const
    {
        return z2Interval_2;
    }
    virtual inline const scalarField& c2Interval() const
    {
        return c2Interval_;
    }
    virtual inline const scalarField& ChiInterval() const
    {
        return ChiInterval_;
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

    const wordList& outputSpecies() const
    {
        return outputSpecies_;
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

    virtual Switch rhoInPvSource() const
    {
        return rhoInPvSource_;
    }

    Switch limitIgnitionRange() const
    {
        return limitIgnitionRange_;
    }

    virtual Switch limitPVSourceWithDelay() const
    {
        return limitPVSourceWithDelay_;
    }

    scalar minZIgnitionRange1() const
    {
        return minZIgnitionRange_1;
    }
    scalar minZIgnitionRange2() const
    {
        return minZIgnitionRange_2;
    }

    scalar maxZIgnitionRange1() const
    {
        return maxZIgnitionRange_1;
    }
    scalar maxZIgnitionRange2() const
    {
        return maxZIgnitionRange_2;
    }

    scalar minCOutOfIgnitionRange() const
    {
        return minCOutOfIgnitionRange_;
    }

    Switch useNormalizedC() const
    {
        return useNormalizedC_;
    }

    virtual scalarField outputSpeciesW() const
    {
        return outputSpeciesW_;
    }

    virtual scalar stoichiometricMixtureFraction() const
    {
        return 0;
    }
    
    virtual scalar stoichiometricMixtureFraction1() const
    {
        return stoichiometricMixtureFraction_1;
    }
    virtual scalar stoichiometricMixtureFraction2() const
    {
        return stoichiometricMixtureFraction_2;
    }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
