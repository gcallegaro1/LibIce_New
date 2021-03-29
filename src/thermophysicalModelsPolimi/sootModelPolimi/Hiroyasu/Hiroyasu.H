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
    Hiroyasu

DESCRIPTION

    Phenomenological soot model developed by Hiroyasu (soot formation) with the
    NSC oxidation formula. Solves for the soot mass fraction (soot).

C++
    listOfSourceFiles
        Hiroyasu.C
    endListOfSourceFiles

AUTHOR


NOTES

Esf = 82000 kJ/kmol;
Esb = 120000 kJ/kmol;

Asf = 3.3e-3;
Asb = 900;

*/
// ------------------------------------------------------------------------- //

#ifndef Hiroyasu_H
#define Hiroyasu_H

#include "sootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class Hiroyasu Declaration
\*---------------------------------------------------------------------------*/


class Hiroyasu
:
    public sootModel
{

private:

    static scalar mwC_;
    static scalar mwO2_;

    volScalarField soot_;

    // Private data
    dictionary coeffsDict_;

    // soot formation rate coefficients
    scalar Af_;
    scalar Tsf_;

    //soot destruction rate coefficients

    scalar Ab_;
    scalar Tsb_;

    // soot precursor

    word precursor_;

    // Private member functions

    //- source terms for soot formation
    tmp<volScalarField> sootRateForm() const;

    //- source terms for soot destruction
    tmp<volScalarField> sootRateDestr() const;

public:

    //- Runtime type information
    TypeName("Hiroyasu");

    // Constructors

        //- Construct from components
        Hiroyasu
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,
            const compressible::momentumTransportModel& turbulence
        );

    // Destructor

        ~Hiroyasu();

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
            FatalErrorIn("Hiroyasu::calculateFlamelet") << " not implemented" << abort(FatalError) << endl;
        }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
