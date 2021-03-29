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

#ifndef PSRNOxLibrary_H
#define PSRNOxLibrary_H

#include "flameletCombustionLibrary.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "NOxLibrary.H"
#include "flameletCombustionLibraryFunctions.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class PSRNOxLibrary
:
    public NOxLibrary
{

private:

        enum tableVariables {progressVariable, mixtureFraction, temperature, pressure, tableEnd_};
        enum NOxVariables {NOxDotNO, NOxDotPV, MaxNOx, NOxEnd_};

        static const label nDimensions_;

        dictionary libraryDict_;

        fileName masterDir_;
        word tableName_;        

        fileName PSRlibraryPath_;

        fileName PSRTableName_;
        Time PSRTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;

        scalarField zInterval_;
        scalarField tInterval_;
        scalarField pInterval_;
        scalarField NOxInterval_;

        scalar ZMin_;
        scalar ZMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        scalarField cInterval_;
        scalarField c2Interval_;
        scalarField z2Interval_;

        label nZIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label cSize_;
        label nNOxIntervals_;

        scalar ZMinForNOx_;
        scalar ZMaxForNOx_;

        PtrList<scalarIOList> tableData_;

        Switch logTime_;
        Switch logTemperature_;

        //- Construct as copy (not implemented)
        PSRNOxLibrary(const PSRNOxLibrary&);

        void operator=(const PSRNOxLibrary&);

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
            const scalarIOList& dataField,
            const PtrList<scalarField>& dataIntervals,
            const scalarField&  pvArray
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
            const scalarIOList& dataField,
            const PtrList<scalarField>& dataIntervals,
            const scalarField&  pvArray
        ) const;


        label getTableFullIndex
        (
            label ipPrev,
            label itPrev,
            label izPrev,
            label icPrev,
            label nTIntervals,
            label nZIntervals,
            label cSize
        ) const;

public:

    //- Runtime type information
    TypeName("PSRNOx");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        PSRNOxLibrary
        (
            dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
        );


    //- Destructor
    virtual ~PSRNOxLibrary();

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
