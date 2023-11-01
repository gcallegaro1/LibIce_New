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
    GalmicheLFS

Description

SourceFiles
    GalmicheLFS.C

\*---------------------------------------------------------------------------*/

#ifndef GalmicheLFS_H
#define GalmicheLFS_H

#include "laminarFlameSpeed.H"

#include "sutherlandTransport.H"

#include "janafThermo.H"
#include "perfectGas.H"

#include "thermoPhysicsTypes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class GalmicheLFS Declaration
\*---------------------------------------------------------------------------*/


class GalmicheLFS
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;

        scalar A_;
        scalar B_;
        scalar C_;
        scalar D_;
        scalar E_;
        scalar alpha1_;
        scalar alpha2_;
        scalar beta1_;
        scalar beta2_;
        scalar gamma1_;
        scalar gamma2_;
        scalar phim_;
        scalar f_;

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
        GalmicheLFS(const GalmicheLFS&);

        void operator=(const GalmicheLFS&);



public:

    //- Runtime type information
    TypeName("GalmicheLFS");

    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        GalmicheLFS
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~GalmicheLFS();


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
#include "GalmicheLFSI.H"

#endif


// ************************************************************************* //
