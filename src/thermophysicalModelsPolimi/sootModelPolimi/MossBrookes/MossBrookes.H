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

    MossBrookes

DESCRIPTION

    Phenomenological soot model developed by MossBrookes with the NSC
    oxidation formula. Solves for the soot volume fraction (fv) and the particle
    number density (n).

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef MossBrookes_H
#define MossBrookes_H

#include "sootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

#include "sutherlandTransport.H"
#include "thermo.H"
#include "janafThermo.H"
#include "perfectGas.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class MossBrookes Declaration
\*---------------------------------------------------------------------------*/


class MossBrookes
:
    public sootModel
{

public:

/*
    class MossBrookesReaction
    {

        private:

            scalar A_;
            scalar Ta_;

        public:

            // construct from dictionary
            MossBrookesReaction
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

    // soot mass fraction (kg/kg)
    volScalarField soot_;


    // particle density [particles/m3]
    volScalarField cNp_;

    // soot volume fraction [m3/m3]
    volScalarField rhosFv_;

    // soot volume fraction [m3/m3]
    volScalarField fv_;

    // Model constants

    dimensionedScalar aAlpha_; // 540
    dimensionedScalar TaAlpha_; // 21100
    dimensionedScalar lAlpha_; // 1.0 unity

    dimensionedScalar mBeta_; // 2/3 upper bound
    dimensionedScalar TaBeta_; // 12100
    dimensionedScalar nBeta_; // 1.0 unity
    dimensionedScalar Cbeta_; // 1.0 unity
    dimensionedScalar Mp_; // 144 kg/kmol

    dimensionedScalar bBeta_; //430

    dimensionedScalar cGamma_;
    dimensionedScalar Gamma_;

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

    // soot dimensions

    dimensionedScalar rhos_;

    // soot precursor
    word precursor_;

    // soot oxidation model
    word sootOxModel_;

    // use output species?
    Switch useOutputSpecies_;

    // precursor molecular weight?
    dimensionedScalar wPrecursor_;

    // oxidizer molecular weight?
    dimensionedScalar wOxidizer_;

    dimensionedScalar ScSoot_;

    Switch includeO2Oxidation_;


    PtrList<gasHThermoPhysics> gasProperties_;

public:

    //- Runtime type information
    TypeName("MossBrookes");

    // Constructors

        //- Construct from components
        MossBrookes
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,
            const compressible::momentumTransportModel& turbulence
        );

    // Destructor

        ~MossBrookes();

    // Member Functions

    //- calculate the soot distribution
        void calculate();
    //- calculate the soot distribution
        void calculateGDI(const volScalarField& Tb){};
        //- calculate the soot
        void calculateFlamelet
        (
            const volScalarField& Chi
        );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
