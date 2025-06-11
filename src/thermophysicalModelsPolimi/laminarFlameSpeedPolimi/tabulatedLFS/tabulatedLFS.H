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
    tabulatedLFS

Description

SourceFiles
    tabulatedLFS.C

\*---------------------------------------------------------------------------*/

#ifndef tabulatedLFS_H
#define tabulatedLFS_H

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
                           Class tabulatedLFS Declaration
\*---------------------------------------------------------------------------*/


class tabulatedLFS
:
    public laminarFlameSpeed
{
    // Private Data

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

        scalarIOList LFSData_;
        scalarIOList deltaLData_;
        PtrList<scalarField> dataIntervals_;

        Switch uniformEqvr_;
        scalar uniformEqvrValue_;
        
        scalar alphaSt_;        //- Stoich. AFR
        word egrFieldName_;     //- Name of the EGR field


    // Private member functions

        scalar SuRef
        (
            scalar phi
        ) const;

        scalar Su0pTphi
        (
            scalar p,
            scalar Tu,
            scalar phi,
            scalar Yres
        ) const;

        tmp<volScalarField> Su0pTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            scalar phi
        ) const;

        tmp<volScalarField> Su0pTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& phi,
            const volScalarField& egr
        ) const;

        scalar deltaLpTphi
        (
            scalar p,
            scalar Tu,
            scalar phi,
            scalar Yres
        ) const;

        tmp<volScalarField> deltaLpTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            scalar phi
        ) const;

        tmp<volScalarField> deltaLpTphi
        (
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
        tabulatedLFS(const tabulatedLFS&);

        void operator=(const tabulatedLFS&);



public:

    //- Runtime type information
    TypeName("tabulatedLFS");

    // Constructors

        //- Construct from dictionary
        tabulatedLFS
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~tabulatedLFS();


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

        tmp<volScalarField> deltaL() const;
        
        tmp<volScalarField> alphaStoich() const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
//#include "tabulatedLFSI.H"

#endif


// ************************************************************************* //
