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
    intakeExhaustSteady

DESCRIPTION


C++
    listOfSourceFiles
        intakeExhaustSteady.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef intakeExhaustSteady_H
#define intakeExhaustSteady_H

#include "gasExchangeSystem.H"

#include "simplePipe.H"
#include "simpleUnsteadyPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class intakeExhaustSteady Declaration
\*---------------------------------------------------------------------------*/


class intakeExhaustSteady
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simplePipe intake_;

    simplePipe exhaust_;

public:

    //- Runtime type information
    TypeName("intakeExhaustSteady");

    // Constructors

        //- Construct from components
        intakeExhaustSteady
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB
        );

    // Destructor

        ~intakeExhaustSteady();

    // Member Functions

    //- calculate the soot distribution
        void update();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
