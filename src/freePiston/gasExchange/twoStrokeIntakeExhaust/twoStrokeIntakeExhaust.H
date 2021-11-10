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
    twoStrokeIntakeExhaust

DESCRIPTION


C++
    listOfSourceFiles
        twoStrokeIntakeExhaust.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef twoStrokeIntakeExhaust_H
#define twoStrokeIntakeExhaust_H

#include "gasExchangeSystem.H"

#include "simpleTwoStrokePipe.H"
#include "simpleUnsteadyPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class twoStrokeIntakeExhaust Declaration
\*---------------------------------------------------------------------------*/


class twoStrokeIntakeExhaust
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleTwoStrokePipe intake_;

    simpleTwoStrokePipe exhaust_;

public:

    //- Runtime type information
    TypeName("twoStrokeIntakeExhaust");

    // Constructors

        //- Construct from components
        twoStrokeIntakeExhaust
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        ~twoStrokeIntakeExhaust();

    // Member Functions

    //- calculate the soot distribution
        void update();
        
        virtual scalar pOverT() const
        {
            return intake_.pOverT();
        }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
