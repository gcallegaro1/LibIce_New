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
    Fusco

DESCRIPTION


C++
    listOfSourceFiles
        Fusco.C
    endListOfSourceFiles

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef Fusco_H
#define Fusco_H

#include "sootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class Fusco Declaration
\*---------------------------------------------------------------------------*/


class Fusco
:
    public sootModel
{

public:

    class FuscoReaction
    {

    private:

        scalar A_;
        scalar Ta_;

    public:

        // construct from dictionary
        FuscoReaction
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

    // soot mass fraction
    volScalarField soot_;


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
    FuscoReaction R1_;
    FuscoReaction R2_;
    FuscoReaction R3_;
    FuscoReaction R4_;
    FuscoReaction R5_;
    FuscoReaction R6_;
    FuscoReaction Ra_;
    FuscoReaction Rb_;
    FuscoReaction Rt_;
    FuscoReaction Rz_;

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
    TypeName("Fusco");

    // Constructors

        //- Construct from components
        Fusco
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,
            const compressible::momentumTransportModel& turbulence
        );

    // Destructor

        ~Fusco();

    // Member Functions

        tmp<volScalarField> soot() const
        {
            return soot_;
        }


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
