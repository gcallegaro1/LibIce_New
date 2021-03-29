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

#ifndef ADFParallelNOxLibrary_H
#define ADFParallelNOxLibrary_H

#include "flameletCombustionLibrary.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "NOxLibrary.H"
#include "flameletCombustionLibraryFunctions.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class ADFParallelNOxLibrary
:
    public NOxLibrary
{

private:

        enum tableVariables {progressVariable, segMF, mixtureFraction, scalarDiss, temperature, pressure, tableEnd_};
        enum NOxVariables {NOxDotNO, NOxDotPV, MaxNOx, NOxEnd_};

        static const label nDimensions_;

        dictionary libraryDict_;

        fileName masterDir_;
        word tableName_;        

        fileName PSRlibraryPath_;

        fileName ADFTableName_;
        Time ADFTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;

        IFstream parallelPropertiesFile_;
        dictionary parallelPropertiesDict_;

        Field<scalarField> procPIntervalsForInterpolation_;
        Field<scalarField> procTIntervalsForInterpolation_;

        Field<scalarField> procPIntervals_;
        Field<scalarField> procTIntervals_;

        Field<scalarField> procPValuesForInterpolation_;
        Field<scalarField> procTValuesForInterpolation_;

        scalarField zInterval_;
        scalarField tInterval_;
        scalarField pInterval_;

        scalarField ChiInterval_;
                
        scalarField NOxInterval_;
        scalarField NOx2Interval_;

        scalarField cInterval_;
        scalarField c2Interval_;
        scalarField z2Interval_;

        scalar ZMin_;
        scalar ZMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        scalar ChiMin_;
        scalar ChiMax_;

        scalar z2Min_;
        scalar z2Max_;

        scalar c2Min_;
        scalar c2Max_;

        label nZIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label nChiIntervals_;
        label cSize_;
        label nNOxIntervals_;

        scalar ZMinForNOx_;
        scalar ZMaxForNOx_;
               
        label nZ2Intervals_;
        label nC2Intervals_;

        PtrList<scalarIOList> tableData_;

        Switch logTime_;
        Switch logTemperature_;

        Switch segregationZ2OnNOx_;

        //- Construct as copy (not implemented)
        ADFParallelNOxLibrary(const ADFParallelNOxLibrary&);

        void operator=(const ADFParallelNOxLibrary&);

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
            const scalarIOList& dataField,
            const PtrList<scalarField>& dataIntervals,
            const scalarField& pvArray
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
            const scalarIOList& dataField,
            const PtrList<scalarField>& dataIntervals,
            const scalarField& pvArray
        ) const;


        label getTableFullIndex
        (
            label ipPrev,
            label itPrev,
            label ichiPrev,
            label izPrev,
            label iz2Prev,
            label icPrev,
            label nTIntervals,
            label nChiIntervals,
            label nZIntervals,
            label nZ2Intervals,
            label nCIntervals
        ) const;

public:

    //- Runtime type information
    TypeName("ADFParallelNOx");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        ADFParallelNOxLibrary
        (
            dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
        );

    //- Destructor
    virtual ~ADFParallelNOxLibrary();

    virtual volScalarField NOxSourceFromC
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
        const volScalarField& normalizedNOx,
        const PtrList<volScalarField>& Y,
        const volScalarField& h,
        volScalarField& Sh
    ) const;

    virtual volScalarField NOxSourceFromNOx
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

    virtual volScalarField NOxMax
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

    virtual scalar ZMinForNOx() const
    {
        return ZMinForNOx_;
    }

    virtual scalar ZMaxForNOx() const
    {
        return ZMaxForNOx_;
    }


};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
