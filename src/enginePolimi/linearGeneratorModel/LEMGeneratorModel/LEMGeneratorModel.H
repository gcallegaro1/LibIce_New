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
    LEMGeneratorModel

DESCRIPTION


C++
    listOfSourceFiles
        LEMGeneratorModel.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef LEMGeneratorModel_H
#define LEMGeneratorModel_H

#include "linearGeneratorModel.H"



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class LEMGeneratorModel Declaration
\*---------------------------------------------------------------------------*/


class LEMGeneratorModel
:
    public linearGeneratorModel
{

private:

    // Private data
    dictionary coeffsDict_;
    
   
    scalar H_;
    scalar N_;
    mutable scalar Bm_;
    scalar Rs_;
    scalar Rl_;
    scalar Ls_;
    scalar Mu_;
    scalar ge_; //effective air gap lenght
    scalar Hc_;
    scalar hm_;
    scalar Tau_;
    scalar Taup_;
    mutable scalar Cr_;
    mutable scalar v1_;
    mutable scalar v2_;
    mutable scalar v3_;
    mutable scalar current_;

    


public:

    //- Runtime type information
    TypeName("LEMGeneratorModel");

    // Constructors

        //- Construct from components
        LEMGeneratorModel
        (
            const dictionary& dict
        );

    // Destructor

        ~LEMGeneratorModel();

    // Member Functions
	
        scalar FGen(scalar vel, scalar time) const;
	scalar C(scalar position, scalar pistonVel, scalar time) const; //current
	scalar E1(scalar position, scalar pistonVel) const; 		//phase A
	scalar E2(scalar position, scalar pistonVel) const; 		//phase B
	scalar E3(scalar position, scalar pistonVel) const; 		//phase C
	scalar Power(scalar position, scalar pistonVel, scalar time) const; //instant electric power
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
