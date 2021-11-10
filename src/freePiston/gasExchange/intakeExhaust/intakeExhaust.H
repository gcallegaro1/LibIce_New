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
    intakeExhaust

DESCRIPTION


C++
    listOfSourceFiles
        intakeExhaust.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef intakeExhaust_H
#define intakeExhaust_H

#include "gasExchangeSystem.H"

#include "simplePipe.H"
#include "simpleUnsteadyPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class intakeExhaust Declaration
\*---------------------------------------------------------------------------*/


class intakeExhaust
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleUnsteadyPipe intake_;

    simplePipe exhaust_;

public:

    //- Runtime type information
    TypeName("intakeExhaust");

    // Constructors

        //- Construct from components
        intakeExhaust
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB
        );

    // Destructor

        ~intakeExhaust();

    // Member Functions

    //- calculate the soot distribution
        void update();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
