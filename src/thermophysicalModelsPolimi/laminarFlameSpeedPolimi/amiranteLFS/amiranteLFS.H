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
    amiranteLFS

Description

SourceFiles
    amiranteLFS.C

\*---------------------------------------------------------------------------*/

#ifndef amiranteLFS_H
#define amiranteLFS_H

#include "laminarFlameSpeed.H"

#include "sutherlandTransport.H"

#include "janafThermo.H"
#include "perfectGas.H"

#include "thermoPhysicsTypes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class amiranteLFS Declaration
\*---------------------------------------------------------------------------*/


class amiranteLFS
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;

        scalar W_;
        scalar eta_;
        scalar xi_;
        scalar f_;

        scalar a2_;
        scalar a1_;
        scalar a0_;

        scalar b2_;
        scalar b1_;
        scalar b0_;

//        scalar alpha_;
//        scalar beta_;

        Switch uniformEqvr_;
        scalar uniformEqvrValue_;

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
        amiranteLFS(const amiranteLFS&);

        void operator=(const amiranteLFS&);



public:

    //- Runtime type information
    TypeName("amiranteLFS");

    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        amiranteLFS
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~amiranteLFS();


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
#include "amiranteLFSI.H"

#endif


// ************************************************************************* //
