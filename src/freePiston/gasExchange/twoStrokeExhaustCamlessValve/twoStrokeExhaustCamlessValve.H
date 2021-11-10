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
    twoStrokeExhaustCamlessValve

DESCRIPTION


C++
    listOfSourceFiles
        twoStrokeExhaustCamlessValve.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef twoStrokeExhaustCamlessValve_H
#define twoStrokeExhaustCamlessValve_H

#include "gasExchangeSystem.H"

#include "simpleTwoStrokePipe.H"
#include "simpleUnsteadyPipe.H"
#include "simpleCamlessPipe.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class twoStrokeExhaustCamlessValve Declaration
\*---------------------------------------------------------------------------*/


class twoStrokeExhaustCamlessValve
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleTwoStrokePipe intake_;

    simpleCamlessPipe exhaust_;

public:

    //- Runtime type information
    TypeName("twoStrokeExhaustCamlessValve");

    // Constructors

        //- Construct from components
        twoStrokeExhaustCamlessValve
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        ~twoStrokeExhaustCamlessValve();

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
