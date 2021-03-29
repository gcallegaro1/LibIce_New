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
    noFlameletSootModel

DESCRIPTION


C++
    listOfSourceFiles
        noFlameletSootModel.C
    endListOfSourceFiles

AUTHOR


*/
// ------------------------------------------------------------------------- //

#ifndef noFlameletSootModel_H
#define noFlameletSootModel_H

#include "flameletSootModel.H"

#include "basicSpecieMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class noFlameletSootModel Declaration
\*---------------------------------------------------------------------------*/


class noFlameletSootModel
:
    public flameletSootModel
{


public:

    //- Runtime type information
    TypeName("off");

    // Constructors

        //- Construct from components
        noFlameletSootModel
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        ~noFlameletSootModel();

        void calculateFlamelet(){};

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
