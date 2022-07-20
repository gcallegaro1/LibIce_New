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
    intakeExhaustInjectorUnsteady

DESCRIPTION


C++
    listOfSourceFiles
        intakeExhaustInjectorUnsteady.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef intakeExhaustInjectorUnsteady_H
#define intakeExhaustInjectorUnsteady_H

#include "gasExchangeSystem.H"

#include "simplePipe.H"
#include "simpleUnsteadyPipe.H"
#include "fuelInjector.H"



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class intakeExhaustInjectorUnsteady Declaration
\*---------------------------------------------------------------------------*/


class intakeExhaustInjectorUnsteady
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleUnsteadyPipe intake_;

    simpleUnsteadyPipe exhaust_;

    fuelInjector injector_;

public:

    //- Runtime type information
    TypeName("intakeExhaustInjectorUnsteady");

    // Constructors

        //- Construct from components
        intakeExhaustInjectorUnsteady
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB
        );

    // Destructor

        ~intakeExhaustInjectorUnsteady();

    // Member Functions

    //- calculate the soot distribution
        void update();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
