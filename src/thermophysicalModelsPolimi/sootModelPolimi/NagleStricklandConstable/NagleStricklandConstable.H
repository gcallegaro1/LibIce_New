// The FOAM Project // File: lateralValves.H
/*
-------------------------------------------------------------------------------
 =========         | Class Interface
 \\      /         |
  \\    /          | Name:   lateralValves
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
CLASS
    NagleStricklandConstable

DESCRIPTION

    Phenomenological soot model developed by Hiroyasu (soot formation) with the
    NSC oxidation formula. Solves for the soot mass fraction (soot).

C++
    listOfSourceFiles
        NagleStricklandConstable.C
    endListOfSourceFiles

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef NagleStricklandConstable_H
#define NagleStricklandConstable_H

#include "sootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class NagleStricklandConstable Declaration
\*---------------------------------------------------------------------------*/


class NagleStricklandConstable
:
    public sootModel
{

private:

    static scalar mwC_;
    static scalar mwO2_;

    volScalarField soot_;

    //- soot volume fraction [m3/m3]
    volScalarField fv_;

    // Private data
    dictionary coeffsDict_;

    // soot formation rate coefficients
    scalar Af_;
    scalar Tsf_;

    //soot destruction rate coefficients

    scalar Coxi_;

    scalar kA_a_;
    scalar kA_Ea_;

    scalar kB_a_;
    scalar kB_Ea_;

    scalar kT_a_;
    scalar kT_Ea_;

    scalar kZ_a_;
    scalar kZ_Ea_;

    // soot dimensions

    scalar rhos_;
    scalar Ds_;

    // soot precursor

    word precursor_;

    //- consume oxidizer?
    Switch consumeOxidizer_;

    //- consume oxidizer?
    Switch consumePrecursor_;

    //- consumed precursor
    volScalarField consPrec_;

    //- consumed oxidizer, O2
    volScalarField consO2_;

    // precursor molecular weight?
    dimensionedScalar wPrecursor_;
    scalar carbonInPrecursor_;
    
    Switch useOutputSpecies_;

    scalar tFormLow_;
    scalar tFormHigh_;

    scalar tOxiLow_;

    // Private member functions

    //- source terms for soot formation
    tmp<volScalarField> sootRateForm() const;

    //- source terms for soot destruction
    tmp<volScalarField> sootRateDestr() const;

public:

    //- Runtime type information
    TypeName("NagleStricklandConstable");

    // Constructors

        //- Construct from components
        NagleStricklandConstable
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,
            const compressible::momentumTransportModel& turbulence
        );

    // Destructor

        ~NagleStricklandConstable();

    // Member Functions

    //- calculate the soot distribution
        void calculate();
    //- calculate the soot distribution
        void calculateGDI(const volScalarField& Tb){};
        //- calculate the soot
        void calculateFlamelet
        (
            const volScalarField& Chi
        )
        {
            FatalErrorIn("Moss::calculateFlamelet") << " not implemented" << abort(FatalError) << endl;
        }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
