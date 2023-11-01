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
    guldersLaminarFlameSpeed

Description

SourceFiles
    guldersLaminarFlameSpeed.C


\*---------------------------------------------------------------------------*/

#ifndef MetghalchiKeck_H
#define MetghalchiKeck_H

#include "laminarFlameSpeed.H"

#include "sutherlandTransport.H"

#include "janafThermo.H"
#include "perfectGas.H"
#include "thermoPhysicsTypes.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class guldersLaminarFlameSpeed Declaration
\*---------------------------------------------------------------------------*/


class MetghalchiKeck
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;

        scalar Xegr_;
        scalar fim_;
        scalar Bfi_;
        scalar Bm_;

    // Private member functions

        inline scalar SuRef
        (
            scalar phi
        ) const;

        inline scalar Su0pTphi
        (
            scalar p,
            scalar Tu,
            scalar phi,
            scalar Yres
        ) const;

        tmp<volScalarField> Su0pTphiXegr
        (
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& phi,
            const volScalarField& egr
        ) const;

        //- Construct as copy (not implemented)
        MetghalchiKeck(const MetghalchiKeck&);

        void operator=(const MetghalchiKeck&);


public:

    //- Runtime type information
    TypeName("MetghalchiKeck");

    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        MetghalchiKeck
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~MetghalchiKeck();


    // Member functions

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> operator()() const;

        tmp<volScalarField> SuFromBetaPDF
        (
            const volScalarField& Z, 
            const volScalarField& Z2, 
            scalar stoichiometricMixtureFraction, 
            const volScalarField& alphaPDF,
            const volScalarField& betaPDF
        )  const
        {
            return operator()();
        }

        tmp<volScalarField> deltaL() const;
        
        tmp<volScalarField> alphaStoich() const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
