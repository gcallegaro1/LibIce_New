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

    flameletLeungLindstedtJones

DESCRIPTION

    Phenomenological soot model developed by flameletLeungLindstedtJones with the NSC
    oxidation formula. Solves for the soot volume fraction (fv) and the particle
    number density (n).

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef flameletLeungLindstedtJones_H
#define flameletLeungLindstedtJones_H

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
                           Class flameletLeungLindstedtJones Declaration
\*---------------------------------------------------------------------------*/


class flameletLeungLindstedtJones
:
    public flameletSootModel
{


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

   // Model constants

    dimensionedScalar aAlpha_; // 540
    dimensionedScalar TaAlpha_; // 21100
    dimensionedScalar lAlpha_; // 1.0 unity

    dimensionedScalar rhos_; // 1800 kg/m3
    dimensionedScalar mBeta_; // 2/3 upper bound
    dimensionedScalar TaBeta_; // 12100
    dimensionedScalar nBeta_; // 1.0 unity
    dimensionedScalar Cbeta_; // 1.0 unity
    dimensionedScalar Mp_; // 144 kg/kmol

    dimensionedScalar bBeta_; //430

    dimensionedScalar Cmin_; //100
    
    dimensionedScalar Coxi_;
    dimensionedScalar Comega_;
    dimensionedScalar etaColl_;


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

    dimensionedScalar c6Ox_;
    dimensionedScalar TaOx_;

    // Temperature
    const volScalarField& T_;

    // soot precursor
    word precursor_;

    // soot oxidation model
    word sootOxModel_;

    PtrList<gasHThermoPhysics> gasProperties_;

    Switch includePrecursorConsumption_;
    
    volScalarField consumedPrecursor_;
    
    scalar carbonAtomsInPrecursor_;

    Switch includeO2Oxidation_;
    
public:

    //- Runtime type information
    TypeName("flameletLeungLindstedtJones");

    // Constructors

        //- Construct from components
        flameletLeungLindstedtJones
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        ~flameletLeungLindstedtJones();

    // Member Functions

        //- calculate the soot
        void calculateFlamelet();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
