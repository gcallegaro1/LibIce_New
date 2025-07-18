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
    tabulatedLFSMultiData

Description
    Class for retriveing multiple tabulated data from laminar flame
    speed tabulation.
    EGR included only with Gulder-like correlation (f_ parameter),
    not tabulated.

SourceFiles
    tabulatedLFSMultiData.C

\*---------------------------------------------------------------------------*/

#ifndef tabulatedLFSMultiData_H
#define tabulatedLFSMultiData_H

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
                           Class tabulatedLFSMultiData Declaration
\*---------------------------------------------------------------------------*/


class tabulatedLFSMultiData
:
    public laminarFlameSpeed
{
    // Private Data

        //- Table
        enum tableVariables {mixtureFraction, temperature, pressure, tableEnd_};

        static const label nDimensions_;

        dictionary coeffsDict_;

        fileName masterDir_;
        word tableName_;
        
        scalar f_; //- coefficient for residual gases influence on Su0

        fileName LFSlibraryPath_;
        fileName LFSTableName_;

        Time LFSTime_;

        IFstream settingsFile_;
        dictionary settingsDict_;

        scalarField eqvInterval_;
        scalarField tInterval_;
        scalarField pInterval_;

        scalar pMinForLibrary_;
        scalar pMaxForLibrary_;

        scalar tMinForLibrary_;
        scalar tMaxForLibrary_;

        scalar eqvMinForLibrary_;
        scalar eqvMaxForLibrary_;

        label nEqvIntervals_;
        label nTIntervals_;
        label nPIntervals_;

        scalar eqvMin_;
        scalar eqvMax_;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;

        PtrList<scalarField> dataIntervals_;

        Switch uniformEqvr_;
        scalar uniformEqvrValue_;
        
        scalar alphaSt_;        //- Stoich. AFR
        word egrFieldName_;     //- Name of the EGR field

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
        //  variables p, Tu and phi.
        //  If tabData name (tabDataName) is "laminarFlameSpeedTable" it corrects
        //  the value according to "f_" parameter for residual gases
        //  content Yres.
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
        //  fields p, Tu and phi.
        //  If tabData name (tabDataName) is "laminarFlameSpeedTable" it corrects
        //  the value according to "f_" parameter for residual gases
        //  content egr.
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
            scalar p,
            scalar T,
            scalar eqv,
            const scalarIOList& dataField
        ) const;

        inline label getTableFullIndex
        (
            label pIndex,
            label tIndex,
            label eqvIndex
        ) const
        {
            label fullI =   eqvIndex+nEqvIntervals_*(tIndex + pIndex*nTIntervals_);
            return fullI;
        }

        //- Construct as copy (not implemented)
        tabulatedLFSMultiData(const tabulatedLFSMultiData&);

        void operator=(const tabulatedLFSMultiData&);

public:

    //- Runtime type information
    TypeName("tabulatedLFSMultiData");

    // Constructors

        //- Construct from dictionary
        tabulatedLFSMultiData
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~tabulatedLFSMultiData();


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
