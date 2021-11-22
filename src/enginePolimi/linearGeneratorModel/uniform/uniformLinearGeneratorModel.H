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
    uniformLinearGeneratorModel

DESCRIPTION


C++
    listOfSourceFiles
        uniformLinearGeneratorModel.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef uniformLinearGeneratorModel_H
#define uniformLinearGeneratorModel_H

#include "linearGeneratorModel.H"



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class uniformLinearGeneratorModel Declaration
\*---------------------------------------------------------------------------*/


class uniformLinearGeneratorModel
:
    public linearGeneratorModel
{

private:

    // Private data
    dictionary coeffsDict_;
    
    scalar Cgf_;

    


public:

    //- Runtime type information
    TypeName("uniformLinearGenerator");

    // Constructors

        //- Construct from components
        uniformLinearGeneratorModel
        (
            const dictionary& dict
        );

    // Destructor

        ~uniformLinearGeneratorModel();

    // Member Functions

        scalar FGen(scalar vel, scalar time) const;

        scalar C(scalar position, scalar pistonVel, scalar time) const //current
        {
            return 0;
        }
        scalar E1(scalar position, scalar pistonVel) const 		//voltage phase A
        {
            return 0;
        }
         scalar E2(scalar position, scalar pistonVel) const 		//voltage phase B
        {
            return 0;
        }
         scalar E3(scalar position, scalar pistonVel) const 		//voltage phase C
        {
            return 0;
        }
        scalar Power(scalar position, scalar pistonVel, scalar time) const //instant electric power
        {
            return 0;
        }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
