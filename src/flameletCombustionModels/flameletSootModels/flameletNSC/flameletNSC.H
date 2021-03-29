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
    flameletNSC

DESCRIPTION

    Phenomenological soot model developed by Hiroyasu (soot formation) with the
    NSC oxidation formula. Solves for the soot mass fraction (soot).

C++
    listOfSourceFiles
        flameletNSC.C
    endListOfSourceFiles

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef flameletNSC_H
#define flameletNSC_H

#include "flameletSootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class flameletNSC Declaration
\*---------------------------------------------------------------------------*/


class flameletNSC
:
    public flameletSootModel
{

private:

    static scalar mwC_;
    static scalar mwO2_;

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
    TypeName("flameletNSC");

    // Constructors

        //- Construct from components
        flameletNSC
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        ~flameletNSC();

    // Member Functions

        void calculateFlamelet();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
