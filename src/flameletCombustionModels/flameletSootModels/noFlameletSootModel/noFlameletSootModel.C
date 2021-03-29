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

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "noFlameletSootModel.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"

namespace Foam
{
    defineTypeNameAndDebug(noFlameletSootModel, 0);
    addToRunTimeSelectionTable(flameletSootModel, noFlameletSootModel, dictionary);




// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

noFlameletSootModel::noFlameletSootModel
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& rho,
    const volScalarField& Chi
)
:
    flameletSootModel(dict, ct, rho, Chi)

{}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

noFlameletSootModel::~noFlameletSootModel()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
