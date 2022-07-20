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
    intakeExhaustInjectorUnsteady

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "intakeExhaustInjectorUnsteady.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(intakeExhaustInjectorUnsteady, 0);
addToRunTimeSelectionTable(gasExchangeSystem, intakeExhaustInjectorUnsteady, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

intakeExhaustInjectorUnsteady::intakeExhaustInjectorUnsteady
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
    injector_(engineDB, ct.p().mesh(), coeffsDict_.subDict("injector"), ct)

{
    Info << "constructing intakeExhaustInjectorUnsteady" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

intakeExhaustInjectorUnsteady::~intakeExhaustInjectorUnsteady()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void intakeExhaustInjectorUnsteady::update()
{

    forAll(sMom_, celli)
    {
        sMom_[celli] = vector::zero;
        sMass_[celli] = 0.0;
        sH_[celli] = 0.0;
        forAll(sYi_, ns)
        {
            sYi_[ns][celli] = 0.0;
            sYti_[ns][celli] = 0.0;
        }
    }

    sMom_.correctBoundaryConditions();
    sMass_.correctBoundaryConditions();
    sH_.correctBoundaryConditions();

    forAll(sYi_, ns)
    {
        sYi_[ns].correctBoundaryConditions();
        sYti_[ns].correctBoundaryConditions();
    }

    Info << "PRE: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

    intake_.update(*this);
    Info << "POST INTAKE: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;
    forAll(sYi_, ns)
    {
        Info << "POST INTAKE: max(sYi) = " << max(sYi_[ns]) << ", min(sMass) = " << min(sYi_[ns]) << endl;
        Info << "POST INTAKE: max(stYi) = " << max(sYti_[ns]) << ", min(sMass) = " << min(sYti_[ns]) << endl;
    }
    exhaust_.update(*this);
    Info << "POST EXHAUST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;
    forAll(sYi_, ns)
    {
        Info << "POST EXHAUST: max(sYi) = " << max(sYi_[ns]) << ", min(sMass) = " << min(sYi_[ns]) << endl;
        Info << "POST EXHAUST: max(stYi) = " << max(sYti_[ns]) << ", min(sMass) = " << min(sYti_[ns]) << endl;
    }
    injector_.update(*this);

    Info << "POST injector: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
