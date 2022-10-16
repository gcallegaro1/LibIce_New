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
    twoStrokeInjectorIntakeExhaust

DESCRIPTION


C++
    listOfSourceFiles
        twoStrokeInjectorIntakeExhaust.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef twoStrokeInjectorIntakeExhaust_H
#define twoStrokeInjectorIntakeExhaust_H

#include "gasExchangeSystem.H"

#include "simpleTwoStrokePipe.H"
#include "simpleUnsteadyPipe.H"

#include "fuelInjector.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class twoStrokeInjectorIntakeExhaust Declaration
\*---------------------------------------------------------------------------*/


class twoStrokeInjectorIntakeExhaust
:
    public gasExchangeSystem
{

private:

    // Private data
    dictionary coeffsDict_;

    simpleTwoStrokePipe intake_;

    simpleTwoStrokePipe exhaust_;

    fuelInjector injector_;

public:

    //- Runtime type information
    TypeName("twoStrokeInjectorIntakeExhaust");

    // Constructors

        //- Construct from components
        twoStrokeInjectorIntakeExhaust
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        ~twoStrokeInjectorIntakeExhaust();

    // Member Functions

    //- calculate the soot distribution
        void update();
        
        virtual scalar pOverT() const
        {
            return intake_.pOverT();
        }

        bool fuelInjection() const
        {
            return true;
        }
        
        void reset();


};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
