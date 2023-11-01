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
    DAdamoLFS

Description

SourceFiles
    DAdamoLFS.C

\*---------------------------------------------------------------------------*/

#ifndef extendedDAdamoLFS_H
#define extendedDAdamoLFS_H

#include "DAdamoLFS.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class DAdamoLFS Declaration
\*---------------------------------------------------------------------------*/


class extendedDAdamoLFS
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;
        dictionary leanCoeffsDict_;
        dictionary richCoeffsDict_;
        
        Switch leanExtension_;
        Switch richExtension_;
        
        scalarField pRange_;
        scalarField TRangeLow_;
        scalarField TRangeMedium_;
        scalarField TRangeHigh_;
        
        scalarList a_;
        scalarList b_;
        scalarList c_;
        scalar f_;
        
        scalar TRef_;
        scalar pRef_;
        
        scalar T0_;
        scalar p0_;
        
        scalar phiLimInf_;
        scalar phiLimSup_;
        
        scalar extremeRich_;
        scalar extremeLean_;
        
        Switch uniformEqvr_;
        scalar uniformEqvrValue_;
        
        Switch showWarnings_;
        
        // Lean
        scalar TWLean_;
        scalar pWLean_;
        
        scalarList mlHigh_;
        scalarList mlMedium_;
        scalarList mlLow_;
        scalarList qlHigh_;
        scalarList qlMedium_;
        scalarList qlLow_;
        
        scalarList l_;
        scalar m2_;
        
        // Rich
        scalar TWRich_;
        scalar pWRich_;
        
        scalarList mrHigh_;
        scalarList mrMedium_;
        scalarList mrLow_;
        scalarList qrHigh_;
        scalarList qrMedium_;
        scalarList qrLow_;
        
        scalarList r_;
        scalar m1_;
        
        
    // Private member functions
        
        inline scalar SuRef
        (
            scalar phi
            
        ) const;
        
        inline scalar alphaCoef
        (
            scalar phi
            
        ) const;
        
        inline scalar betaCoef
        (
            scalar phi
            
        ) const;
        
        inline scalar blendCoef
        (
            scalar p,
            scalar Tu,
            scalar phi
        ) const;
        
        inline scalar TSF
        (
            scalar p,
            scalar Tu,
            scalar phi
        ) const;
        
        inline scalar PSF
        (
            scalar p,
            scalar phi
        ) const;
        
        inline scalar Su0pTphi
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
        
        //- Construct as copy (not implemented)
        extendedDAdamoLFS(const extendedDAdamoLFS&);

        void operator=(const extendedDAdamoLFS&);
    
    // Protected member functions

public:

    //- Runtime type information
    TypeName("extendedDAdamoLFS");

    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        extendedDAdamoLFS
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );
    
    // Destructor

        ~extendedDAdamoLFS();
    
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
#include "extendedDAdamoLFSI.H"

#endif


// ************************************************************************* //
