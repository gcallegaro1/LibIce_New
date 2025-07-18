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
    tabulatedEGRLFSMultiData

Description
    Class for retriveing multiple tabulated data from laminar flame
    speed tabulation.
    EGR is included as independent variable of the table.

SourceFiles
    tabulatedEGRLFSMultiData.C

\*---------------------------------------------------------------------------*/

#ifndef tabulatedEGRLFSMultiData_H
#define tabulatedEGRLFSMultiData_H

#include "laminarFlameSpeed.H"

#include "sutherlandTransport.H"

#include "janafThermo.H"
#include "perfectGas.H"

#include "thermoPhysicsTypes.H"
#include "scalarIOList.H"
#include "IFstream.H"
#include "flameletCombustionLibraryFunctions.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class tabulatedEGRLFSMultiData Declaration
\*---------------------------------------------------------------------------*/


class tabulatedEGRLFSMultiData
:
    public laminarFlameSpeed
{
    // Private Data

        //- Table
        enum tableVariables {mixtureFraction, temperature, pressure, EGR, tableEnd_};

        static const label nDimensions_;

        dictionary coeffsDict_;

        fileName masterDir_;
        word tableName_;
        
        fileName LFSlibraryPath_;
        fileName LFSTableName_;

        Time LFSTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;

        scalarField eqvInterval_;
        scalarField tInterval_;
        scalarField pInterval_;
        scalarField egrInterval_;

        scalar pMinForLibrary_;
        scalar pMaxForLibrary_;

        scalar tMinForLibrary_;
        scalar tMaxForLibrary_;

        scalar eqvMinForLibrary_;
        scalar eqvMaxForLibrary_;
        
        scalar egrMinForLibrary_;
        scalar egrMaxForLibrary_;

        label nEqvIntervals_;
        label nTIntervals_;
        label nPIntervals_;
        label nEGRIntervals_;

        scalar eqvMin_;
        scalar eqvMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;
        
        scalar EGRMin_;
        scalar EGRMax_;

        PtrList<scalarField> dataIntervals_;

        Switch uniformEqvr_;
        scalar uniformEqvrValue_;
        
        scalar alphaSt_;        //- Stoich. AFR
        word egrFieldName_;     //- Name of the EGR field
        
        volScalarField* const egrStarPtr_;    //- Pointer to EGR value corrected to enter in LFS table

        //- Tabulated fields handling

            wordList availTabDataNames_;                    //- List of available tabulated fields names

            word tabDataToReadListName_;                    //- Name of the dictionary entry including the user tabFields to read
            DynamicList<word> tabDataNames_;                //- List of names of tabulated fields to read
            PtrList<dimensionSet> tabDataDims_;             //- List of dimensions of tabulated fields to read
            DynamicList< autoPtr<scalarIOList> > tabData_;  //- List of tabulated fields to read

    // Private member functions

        // - Read names and dimensions of tabulated data that the user desires to read
        void getTabDataToReadNamesDims
        (
            const dictionary& tableSubDict,
            const wordList& availTabDataNames,
            const word& tabDataToReadList,
            DynamicList<word>& tabDataNames,
            PtrList<dimensionSet>& tabDataDims,
            const bool& debug=false
        );

        // - Get the index of the tabulated field called "tabDataName".
        //   If not available, it returns -1.
        label getTabDataIndex
        (
            const word& tabDataName
        ) const;

        //- Get the tabData value from multi-linear interpolation of
        //  variables p, Tu, phi and Yres (EGR).
        scalar tabDataPTPhi
        (
            const autoPtr<scalarIOList>& tabData,
            const word& tabDataName,
            scalar p,
            scalar Tu,
            scalar phi,
            scalar Yres
        ) const;

        //- Get the tabData volScalarField from multi-linear interpolation of
        //  fields p, Tu, phi and egr.
        tmp<volScalarField> tabDataPTPhi
        (
            const autoPtr<scalarIOList>& tabData,
            const word& tabDataName,
            const dimensionSet& tabDataDim,
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& phi,
            const volScalarField& egr
        ) const;

        scalar multiLinearInterpolation
        (
            label ieqvPrev,
            label ieqvNext,
            label ituPrev,
            label ituNext,
            label ipPrev,
            label ipNext,
            label iegrPrev,
            label iegrNext,
            scalar p,
            scalar T,
            scalar eqv,
            scalar egr,
            const scalarIOList& dataField
        ) const;

        inline label getTableFullIndex
        (
            label pIndex,
            label tIndex,
            label eqvIndex,
            label egrIndex
        ) const
        {
            label fullI =   egrIndex + nEGRIntervals_*(eqvIndex + nEqvIntervals_*(tIndex + pIndex*nTIntervals_));
            return fullI;
        }

        //- Construct as copy (not implemented)
        tabulatedEGRLFSMultiData(const tabulatedEGRLFSMultiData&);

        void operator=(const tabulatedEGRLFSMultiData&);

        //- Function to update the corrected EGR value to enter in LFS table
        void calcEGRForTable
        (
            const volScalarField& phi,
            bool verbose
        ) const;

public:

    //- Runtime type information
    TypeName("tabulatedEGRLFSMultiData");

    // Constructors

        //- Construct from dictionary
        tabulatedEGRLFSMultiData
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~tabulatedEGRLFSMultiData();


    // Member functions

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> operator()() const;

        //- Return the average laminar flame speed value integrated in the mixture fraction space [m/s]
        tmp<volScalarField> SuFromBetaPDF
        (
            const volScalarField& Z,
            const volScalarField& Z2,
            scalar stoichiometricMixtureFraction,
            const volScalarField& alphaPDF,
            const volScalarField& betaPDF
        )  const;

        //- Return the laminar flame thickness [m]
        tmp<volScalarField> deltaL() const;
        
        //- Return the global stoichiometric air-fuel ratio [-]
        tmp<volScalarField> alphaStoich() const;

        //- Return the tabulated data whose name is "tabDataName"
        tmp<volScalarField> getFromTable
        (
            const word& tabDataName
        )  const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif


// ************************************************************************* //
