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

#ifndef definedPSRflameletLibrary_H
#define definedPSRflameletLibrary_H

#include "flameletCombustionLibrary.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "flameletCombustionLibraryFunctions.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class definedPSRflameletLibrary
:
    public flameletCombustionLibrary
{

private:

        enum tableVariables {progressVariable, mixtureFraction, temperature, pressure, tableEnd_};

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
        scalarField tInterval_;
        scalarField pInterval_;


        scalar ZMin_;
        scalar ZMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        label nSubCycles_;

        scalarField cInterval_;
        scalarField c2Interval_;
        scalarField z2Interval_;
        scalarField ChiInterval_;

        label nZIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label cSize_;

        scalar stoichiometricMixtureFraction_;
        scalar equivMaxForLibrary_;
        scalar equivMinForLibrary_;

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

        scalar minZIgnitionRange_;
        scalar maxZIgnitionRange_;
        scalar minCOutOfIgnitionRange_;
        scalarField outputSpeciesW_;

        scalar ATOL_;
        
        Switch limitRRInPhiRange_;
        scalar ZMinForRange_;
        scalar ZMaxForRange_;

        //- Construct as copy (not implemented)
        definedPSRflameletLibrary(const definedPSRflameletLibrary&);

        void operator=(const definedPSRflameletLibrary&);

        scalar multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Z,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalarField multiLinearInterpolation
        (
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label itPrev,
            label itNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Z,
            scalar c,
            const PtrList<scalarIOList>& dataFields
        ) const;

        scalar interpolateCDot
        (
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Z,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalar interpolateCMax
        (
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Z,
            scalar c,
            const scalarIOList& dataField
        ) const;

        scalar interpolateC0
        (
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Z,
            scalar c,
            const scalarIOList& dataField
        ) const;

        inline label getTableFullIndex
        (
            label pIndex,
            label tIndex,
            label zIndex,
            label cIndex
        ) const
        {
            label fullI =   cIndex + cSize_*(zIndex+nZIntervals_*(tIndex + pIndex*nTIntervals_));
            return fullI;
        }

public:

    //- Runtime type information
    TypeName("definedPSR");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        definedPSRflameletLibrary
        (
            dictionary dict, const Time& T
        );


    //- Destructor
    virtual ~definedPSRflameletLibrary();

    virtual inline const scalarField& cInterval() const
    {
        return cInterval_;
    }
    virtual inline const scalarField& zInterval() const
    {
        return zInterval_;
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

    scalar minZIgnitionRange() const
    {
        return minZIgnitionRange_;
    }

    scalar maxZIgnitionRange() const
    {
        return maxZIgnitionRange_;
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
        return stoichiometricMixtureFraction_;
    }


    virtual scalar stoichiometricMixtureFraction1() const
    {
        return 0;
    }
    
    virtual scalar stoichiometricMixtureFraction2() const
    {
        return 0;
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
