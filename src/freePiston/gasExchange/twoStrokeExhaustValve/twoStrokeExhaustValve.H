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
    twoStrokeExhaustValve

DESCRIPTION


C++
    listOfSourceFiles
        twoStrokeExhaustValve.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef twoStrokeExhaustValve_H
#define twoStrokeExhaustValve_H

#include "gasExchangeSystem.H"

#include "simpleTwoStrokePipe.H"
#include "simpleUnsteadyPipe.H"
#include "simplePipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class twoStrokeExhaustValve Declaration
\*---------------------------------------------------------------------------*/


class twoStrokeExhaustValve
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleTwoStrokePipe intake_;

    simplePipe exhaust_;

public:

    //- Runtime type information
    TypeName("twoStrokeExhaustValve");

    // Constructors

        //- Construct from components
        twoStrokeExhaustValve
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        ~twoStrokeExhaustValve();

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
