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
    tabulatedLFSDualFuel

Description
    Tabulation of:
    -) Laminar flame speed
    -) Laminar flame thickness
    -) Global stoichiometric air-fuel ratio 
    for dual-fuel combustion.

SourceFiles
    tabulatedLFSDualFuel.C

\*---------------------------------------------------------------------------*/

#ifndef tabulatedLFSDualFuel_H
#define tabulatedLFSDualFuel_H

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
                           Class tabulatedLFSDualFuel Declaration
\*---------------------------------------------------------------------------*/


class tabulatedLFSDualFuel
:
    public laminarFlameSpeed
{
    // Private Data

        enum tableVariables {mixtureFraction2, mixtureFraction1, temperature, pressure, tableEnd_};

        static const label nDimensions_;
        static const label nDimensionsAS_;

        dictionary coeffsDict_;

        fileName masterDir_;
        word tableName_;

        fileName LFSlibraryPath_;
        fileName LFSTableName_;

        Time LFSTime_;

        //- Table properties for "Laminar flame speed" and "Laminar flame thickness" tables
        IFstream settingsFile_;
        dictionary settingsDict_;
        
        //- Table properties for "Stoichiometric air-fuel ratio" table
        //  TO REMOVE AND MERGE WITH settingsFile, when LFSTable can be generated with Phi = 0.0.
        IFstream settingsAlphaStoichFile_;
        dictionary settingsAlphaStoichDict_;

        scalarField zInterval_1;
        scalarField zInterval_2;
        scalarField tInterval_;
        scalarField pInterval_;

        scalar pMinForLibrary_;
        scalar pMaxForLibrary_;

        scalar tMinForLibrary_;
        scalar tMaxForLibrary_;

        scalar zMinForLibrary_1;
        scalar zMaxForLibrary_1;
        scalar zMinForLibrary_2;
        scalar zMaxForLibrary_2;
        
        label nZIntervals_1;
        label nZIntervals_2;
        label nTIntervals_;
        label nPIntervals_;

        scalar ZMin_1;
        scalar ZMax_1;
        scalar ZMin_2;
        scalar ZMax_2;

        scalar TMin_;
        scalar TMax_;

        scalar pMin_;
        scalar pMax_;
        
        //- Z1 and Z2 intervals for Stoichiometric air-fuel ratio" table
        //  TO REMOVE AND MERGE WITH settingsFile, when LFSTable can be generated with Phi = 0.0.
        scalarField zIntervalAS_1;
        scalarField zIntervalAS_2;
        
        label nZIntervalsAS_1;
        label nZIntervalsAS_2;
        
        scalar ZMinAS_1;
        scalar ZMaxAS_1;
        scalar ZMinAS_2;
        scalar ZMaxAS_2;
        
        //- Tables for "Laminar flame speed" and "Laminar flame thickness" 
        scalarIOList LFSData_;
        scalarIOList deltaLData_;
        PtrList<scalarField> dataIntervals_;
        
        //- Table for "Stoichiometric air-fuel ratio"
        scalarIOList alphaStoichData_;
        PtrList<scalarField> dataIntervalsAS_;

        Switch uniformZ_1;            
        scalar uniformZValue_1;
        Switch uniformZ_2;            
        scalar uniformZValue_2;       

    // Private member functions

        scalar Su0pTphi
        (
            scalar p,
            scalar Tu,
            scalar ZFuel1,
            scalar ZFuel2
        ) const;

        tmp<volScalarField> Su0pTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& ZFuel1,
            const volScalarField& ZFuel2
        ) const;

        scalar deltaLpTphi
        (
            scalar p,
            scalar Tu,
            scalar ZFuel1,
            scalar ZFuel2
        ) const;

        tmp<volScalarField> deltaLpTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& ZFuel1,
            const volScalarField& ZFuel2
        ) const;
        
        scalar alphaStoichZ1Z2
        (
            scalar ZFuel1,
            scalar ZFuel2
        ) const;

        tmp<volScalarField> alphaStoichZ1Z2
        (
            const volScalarField& p,
            const volScalarField& ZFuel1,
            const volScalarField& ZFuel2
        ) const;

        //- Interpolation of "Laminar flame speed" and "Laminar flame thickness" tables
        scalar multiLinearInterpolation
        (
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
            const scalarIOList& dataField
        ) const;

        inline label getTableFullIndex
        (
            label pIndex,
            label tIndex,
            label iZIndex1,
            label iZIndex2
        ) const
        {
            label fullI =   iZIndex2 + nZIntervals_2*(iZIndex1 + nZIntervals_1*(tIndex + nTIntervals_*pIndex));
            return fullI;
        }
        
        //- Interpolation of "Stoichiometric air-fuel ratio" table
        scalar multiLinearInterpolation
        (
            label izPrev1,
            label izNext1,
            label izPrev2,
            label izNext2,
            scalar ZFuel1,
            scalar ZFuel2,
            const scalarIOList& dataField
        ) const;
        
        inline label getTableFullIndex
        (
            label iZIndex1,
            label iZIndex2
        ) const
        {
            label fullI =   iZIndex2 + nZIntervalsAS_2*iZIndex1;
            return fullI;
        }

        //- Construct as copy (not implemented)
        tabulatedLFSDualFuel(const tabulatedLFSDualFuel&);

        void operator=(const tabulatedLFSDualFuel&);



public:

    //- Runtime type information
    TypeName("tabulatedLFSDualFuel");

    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        //- Construct from dictionary and psiuReactionThermo
        tabulatedLFSDualFuel
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~tabulatedLFSDualFuel();


    // Member functions

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> operator()() const;

        //- Return the average laminar flame speed value integrated in the mixture fraction space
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

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
//#include "tabulatedLFSDualFuelI.H"

#endif


// ************************************************************************* //
