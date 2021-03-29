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

#ifndef ADFSPflameletLibrary_H
#define ADFSPflameletLibrary_H

#include "flameletCombustionLibrary.H"
//#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "floatScalar.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class ADFSPflameletLibrary
:
    public flameletCombustionLibrary
{

private:

        enum tableVariables {progressVariable, segMF, mixtureFraction, scalarDiss, temperature, pressure, tableEnd_};

        //enum tableVariables {progressVariable, segMF, mixtureFraction, temperature, scalarDiss, pressure, tableEnd_};

        static const label nDimensions_;

        dictionary libraryDict_;

        fileName masterDir_;
        word tableName_;

        fileName PSRlibraryPath_;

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
        scalarField cInterval_;
        scalarField z2Interval_;
        scalarField c2Interval_;
        scalarField ChiInterval_;

        scalar ZMin_;
        scalar ZMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        scalar cMin_;
        scalar cMax_;

        scalar z2Min_;
        scalar z2Max_;

        scalar c2Min_;
        scalar c2Max_;

        scalar ChiMin_;
        scalar ChiMax_;

        label nSubCycles_;

        label nZIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label nCIntervals_;
        label nZ2Intervals_;
        label nC2Intervals_;
        label nChiIntervals_;

        scalar stoichiometricMixtureFraction_;
        scalar equivMaxForLibrary_;
        scalar equivMinForLibrary_;

//        PtrList<scalarIOList> tableData_;
//        PtrList<scalarField> tableData_;
        PtrList<Field<floatScalar> > tableData_;
        scalarField maxTableData_;
        scalarField minTableData_;

        PtrList<scalarField> dataIntervals_;

        Switch logTemperature_;
        Switch logTime_;

        scalar minCForCDot_;

        Switch pvSourceFromTime_;
        scalarField outputSpeciesW_;

        //- Construct as copy (not implemented)
        ADFSPflameletLibrary(const ADFSPflameletLibrary&);

        void operator=(const ADFSPflameletLibrary&);

        void getClosestIndexes
        (
            label& iPrev,
            label& iNext,
            scalar x,
            const scalarField& vX,
            scalar vMin,
            scalar vMax
        ) const;

        label binarySearch(const scalarField& v, label start, label end, const scalar& x) const;

        scalar multiLinearInterpolation
        (
            label ic2Prev,
            label ic2Next,
            label iz2Prev,
            label iz2Next,
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label iChiPrev,
            label iChiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Chi,
            scalar Z,
            scalar c,
            scalar Z2,
            scalar c2,
//            const scalarField& dataField
            const Field<floatScalar>& dataField
        ) const;

        scalarField multiLinearInterpolation
        (
            label ic2Prev,
            label ic2Next,
            label iz2Prev,
            label iz2Next,
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label iChiPrev,
            label iChiNext,
            label itPrev,
            label itNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Chi,
            scalar Z,
            scalar c,
            scalar Z2,
            scalar c2,
            const PtrList<Field<floatScalar> >& dataFields
        ) const;

        scalar interpolateCDot
        (
            label ic2Prev,
            label ic2Next,
            label iz2Prev,
            label iz2Next,
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label iChiPrev,
            label iChiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Chi,
            scalar Z,
            scalar c,
            scalar Z2,
            scalar c2,
            const Field<floatScalar>& dataField
        ) const;

// Aggiungo interpolated cMax e c0 come nel definedPSR ----------------------------


        scalar interpolateCMax
        (
            label ic2Prev,
            label ic2Next,
            label iz2Prev,
            label iz2Next,
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label iChiPrev,
            label iChiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Chi,
            scalar Z,
            scalar c,
            scalar Z2,
            scalar c2,
            const Field<floatScalar>& dataField
        ) const;

        scalar interpolateC0
        (
            label ic2Prev,
            label ic2Next,
            label iz2Prev,
            label iz2Next,
            label icPrev,
            label icNext,
            label izPrev,
            label izNext,
            label iChiPrev,
            label iChiNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            scalar p,
            scalar T,
            scalar Chi,
            scalar Z,
            scalar c,
            scalar Z2,
            scalar c2,
            const Field<floatScalar>& dataField
        ) const;
//----------------------------------------------------------------

        label getTableFullIndex
        (
            label ipPrev,
            label itPrev,
            label ichiPrev,
            label izPrev,
            label iz2Prev,
            label icPrev
//            label ic2Prev
        ) const;

public:

    //- Runtime type information
    TypeName("ADFSP");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        ADFSPflameletLibrary
        (
            dictionary dict, const Time& T
        );


    //- Destructor
    virtual ~ADFSPflameletLibrary();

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



    virtual volScalarField pvSource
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

// se li ho aggiunti prima, definisco cMax e c0----------------

    virtual volScalarField cMax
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

    virtual volScalarField c0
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
//-------------------------------------------------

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
