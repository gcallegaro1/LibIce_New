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
    flameletFusco

DESCRIPTION


C++
    listOfSourceFiles
        flameletFusco.C
    endListOfSourceFiles

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef flameletFusco_H
#define flameletFusco_H

#include "flameletSootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class flameletFusco Declaration
\*---------------------------------------------------------------------------*/


class flameletFusco
:
    public flameletSootModel
{

public:

    class flameletFuscoReaction
    {

    private:

        scalar A_;
        scalar Ta_;

    public:

        // construct from dictionary
        flameletFuscoReaction
        (
            const dictionary& dict
        )
        :
        A_(readScalar(dict.lookup("A"))),
        Ta_(readScalar(dict.lookup("Ta"))){}

        // member function
        scalar reactionRate(const scalar& T)
        {
            return A_*exp(-Ta_/T);
        }

    };

private:

    static dimensionedScalar mwC_;
    static dimensionedScalar mwO2_;
    static dimensionedScalar Na_;

    // Private data
    dictionary coeffsDict_;

    // acetylene concentration [mol/cm3]
    volScalarField cC2H2_;

    // particle density [particles/cm3]
    volScalarField cNp_;

    // precursor radical concentration [mol/cm3]
    volScalarField cPR_;

    // soot volume fraction [cm^3/cm^3]
    volScalarField fv_;

    // Temperature
    const volScalarField& T_;

    // Reaction coefficients
    flameletFuscoReaction R1_;
    flameletFuscoReaction R2_;
    flameletFuscoReaction R3_;
    flameletFuscoReaction R4_;
    flameletFuscoReaction R5_;
    flameletFuscoReaction R6_;
    flameletFuscoReaction Ra_;
    flameletFuscoReaction Rb_;
    flameletFuscoReaction Rt_;
    flameletFuscoReaction Rz_;

    // coagulation constant
    scalar kK_;

    // soot diameter
    scalar Ds_;

    // soot molecular weight
    dimensionedScalar mwSoot_;

    // fuel molecular weight
    dimensionedScalar mwFuel_;

    // soot molecular weight
    dimensionedScalar mwPR_;

    // soot density weight
    dimensionedScalar rhoSoot_;

    // carbon atoms in the fuel
    scalar m_;

    // Fuel specie name
    word fuelName_;


public:

    //- Runtime type information
    TypeName("flameletFusco");

    // Constructors

        //- Construct from components
        flameletFusco
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        ~flameletFusco();

    // Member Functions

        tmp<volScalarField> soot() const
        {
            return soot_;
        }

        void calculateFlamelet();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
