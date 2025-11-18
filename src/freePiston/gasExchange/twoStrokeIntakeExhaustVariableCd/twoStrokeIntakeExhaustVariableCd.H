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
    twoStrokeIntakeExhaustVariableCd

DESCRIPTION


C++
    listOfSourceFiles
        twoStrokeIntakeExhaustVariableCd.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef twoStrokeIntakeExhaustVariableCd_H
#define twoStrokeIntakeExhaustVariableCd_H

#include "gasExchangeSystem.H"

#include "simpleTwoStrokePipeVariableCd.H"
#include "simpleUnsteadyPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class twoStrokeIntakeExhaustVariableCd Declaration
\*---------------------------------------------------------------------------*/


class twoStrokeIntakeExhaustVariableCd
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleTwoStrokePipeVariableCd intake_;

    simpleTwoStrokePipeVariableCd exhaust_;

public:

    //- Runtime type information
    TypeName("twoStrokeIntakeExhaustVariableCd");

    // Constructors

        //- Construct from components
        twoStrokeIntakeExhaustVariableCd
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        ~twoStrokeIntakeExhaustVariableCd();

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
