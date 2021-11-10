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

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "intakeExhaustTransfer.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(intakeExhaustTransfer, 0);
addToRunTimeSelectionTable(gasExchangeSystem, intakeExhaustTransfer, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

intakeExhaustTransfer::intakeExhaustTransfer
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const engineTime& engineDB
)
:
    gasExchangeSystem(dict, ct, engineDB),
    coeffsDict_(dict.subDict("splitCycle").subDict(typeName + "Data")),
    intake_(engineDB, ct.p().mesh(), coeffsDict_.subDict("intake"), ct),
    exhaust_(engineDB, ct.p().mesh(), coeffsDict_.subDict("exhaust"), ct),
    ieTransfer_(engineDB, ct.p().mesh(), coeffsDict_.subDict("transfer"), ct)

{
    Info << "constructing intakeExhaustTransfer" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

intakeExhaustTransfer::~intakeExhaustTransfer()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void intakeExhaustTransfer::update()
{

    forAll(sMom_, celli)
    {
        sMom_[celli] = vector::zero;
        sMass_[celli] = 0.0;
        sH_[celli] = 0.0;
        forAll(sYi_, ns)
        {
            sYi_[ns][celli] = 0.0;
        }
    }

    sMom_.correctBoundaryConditions();
    sMass_.correctBoundaryConditions();
    sH_.correctBoundaryConditions();

    forAll(sYi_, ns)
    {
        sYi_[ns].correctBoundaryConditions();
    }

    Info << "PRE: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

    intake_.update(*this);
    Info << "POST INTAKE: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;
    exhaust_.update(*this);
    Info << "POST EXHAUST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;
    ieTransfer_.update(*this);
    Info << "POST TRANSFER: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

    Info << "POST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
