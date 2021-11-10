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
    intakeExhaustTransfer

DESCRIPTION


C++
    listOfSourceFiles
        intakeExhaustTransfer.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef intakeExhaustTransfer_H
#define intakeExhaustTransfer_H

#include "gasExchangeSystem.H"

#include "simplePipe.H"
#include "transferPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class intakeExhaustTransfer Declaration
\*---------------------------------------------------------------------------*/


class intakeExhaustTransfer
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simplePipe intake_;

    simplePipe exhaust_;

    transferPipe ieTransfer_;

public:

    //- Runtime type information
    TypeName("intakeExhaustTransfer");

    // Constructors

        //- Construct from components
        intakeExhaustTransfer
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB
        );

    // Destructor

        ~intakeExhaustTransfer();

    // Member Functions

    //- calculate the soot distribution
        void update();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
