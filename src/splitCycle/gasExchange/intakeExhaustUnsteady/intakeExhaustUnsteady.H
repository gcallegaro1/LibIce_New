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
    intakeExhaustUnsteady

DESCRIPTION


C++
    listOfSourceFiles
        intakeExhaustUnsteady.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef intakeExhaustUnsteady_H
#define intakeExhaustUnsteady_H

#include "gasExchangeSystem.H"

#include "simplePipe.H"
#include "simpleUnsteadyPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class intakeExhaustUnsteady Declaration
\*---------------------------------------------------------------------------*/


class intakeExhaustUnsteady
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleUnsteadyPipe intake_;

    simpleUnsteadyPipe exhaust_;

public:

    //- Runtime type information
    TypeName("intakeExhaustUnsteady");

    // Constructors

        //- Construct from components
        intakeExhaustUnsteady
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB
        );

    // Destructor

        ~intakeExhaustUnsteady();

    // Member Functions

    //- calculate the soot distribution
        void update();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
