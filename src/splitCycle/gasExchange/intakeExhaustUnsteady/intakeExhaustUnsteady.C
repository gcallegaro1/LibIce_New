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
    intakeExhaustUnsteady

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "intakeExhaustUnsteady.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(intakeExhaustUnsteady, 0);
addToRunTimeSelectionTable(gasExchangeSystem, intakeExhaustUnsteady, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

intakeExhaustUnsteady::intakeExhaustUnsteady
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const engineTime& engineDB
)
:
    gasExchangeSystem(dict, ct, engineDB),
    coeffsDict_(dict.subDict("splitCycle").subDict(typeName + "Data")),
    intake_(engineDB, ct.p().mesh(), coeffsDict_.subDict("intake"), ct),
    exhaust_(engineDB, ct.p().mesh(), coeffsDict_.subDict("exhaust"), ct)

{
    Info << "constructing intakeExhaustUnsteady" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

intakeExhaustUnsteady::~intakeExhaustUnsteady()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void intakeExhaustUnsteady::update()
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

    Info << "POST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
