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

CLASS

    flameletMoss

DESCRIPTION

    Phenomenological soot model developed by flameletMoss with the NSC
    oxidation formula. Solves for the soot volume fraction (fv) and the particle
    number density (n).

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef flameletMoss_H
#define flameletMoss_H

#include "flameletSootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

#include "sutherlandTransport.H"
#include "janafThermo.H"
#include "perfectGas.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class flameletMoss Declaration
\*---------------------------------------------------------------------------*/


class flameletMoss
:
    public flameletSootModel
{

/* public:

   class flameletMossReaction
    {

        private:

            scalar A_;
            scalar Ta_;

        public:

            // construct from dictionary
            flameletMossReaction
            (
                const dictionary& dict
            )
            :
            A_(readScalar(dict.lookup("A"))),
            Ta_(readScalar(dict.lookup("Ta"))){}

            // member function
            scalarField reactionRate(const scalarField& T)
            {
                return A_*exp(-Ta_/T);
            }

    };
*/

private:

    static dimensionedScalar mwC_;
    static dimensionedScalar mwO2_;
    static dimensionedScalar mwOH_;
    static dimensionedScalar Na_;
    static dimensionedScalar RR_;

    // Private data
    dictionary coeffsDict_;
    
    // particle density [particles/m3]
    volScalarField cNp_;

    // soot volume fraction [m3/m3]
    // volScalarField fv_;
    volScalarField rhosFv_;

    volScalarField consumedPrecursor_;

    Switch includePrecursorConsumption_;

   // Model constants

    dimensionedScalar Calpha_;
    dimensionedScalar Talpha_;
    dimensionedScalar Cbeta_;
    dimensionedScalar Cgamma_;
    dimensionedScalar Tgamma_;
    dimensionedScalar Cdelta_;

    dimensionedScalar cGamma_;
    dimensionedScalar Gamma_;
    
    dimensionedScalar Coxi_;
    
    dimensionedScalar kA_a_;
    dimensionedScalar kA_Ta_;

    dimensionedScalar kB_a_;
    dimensionedScalar kB_Ta_;

    dimensionedScalar kT_a_;
    dimensionedScalar kT_Ta_;

    dimensionedScalar kZ_a_;
    dimensionedScalar kZ_Ta_;

    dimensionedScalar kLBT_a_;
    dimensionedScalar kLBT_Ta_;

    // Temperature
    const volScalarField& T_;

    // soot dimensions

    dimensionedScalar rhos_;

    // soot precursor
    word precursor_;

    // soot oxidation model
    word sootOxModel_;

    PtrList<gasHThermoPhysics> gasProperties_;

public:

    //- Runtime type information
    TypeName("flameletMoss");

    // Constructors

        //- Construct from components
        flameletMoss
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        ~flameletMoss();

    // Member Functions

        //- calculate the soot
        void calculateFlamelet();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
