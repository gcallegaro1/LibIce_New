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

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "twoStrokeInjectorIntakeExhaust.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(twoStrokeInjectorIntakeExhaust, 0);
addToRunTimeSelectionTable(gasExchangeSystem, twoStrokeInjectorIntakeExhaust, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

twoStrokeInjectorIntakeExhaust::twoStrokeInjectorIntakeExhaust
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const freePistonLinearGenerator& engineDB
)
:
    gasExchangeSystem(dict, ct, engineDB),
    coeffsDict_(dict.subDict("freePiston").subDict(typeName + "Data")),
    intake_(engineDB, ct.p().mesh(), coeffsDict_.subDict("intake"), ct),
    exhaust_(engineDB, ct.p().mesh(), coeffsDict_.subDict("exhaust"), ct),
    injector_(engineDB, ct.p().mesh(), coeffsDict_.subDict("injector"), ct)


{
    Info << "constructing twoStrokeInjectorIntakeExhaust" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

twoStrokeInjectorIntakeExhaust::~twoStrokeInjectorIntakeExhaust()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

void twoStrokeInjectorIntakeExhaust::reset()
{
    injector_.injectionSet() = false;
}

void twoStrokeInjectorIntakeExhaust::update()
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
    exhaust_.update(*this);
    Info << "POST EXHAUST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;
    
    if(engineTime_.pistonHeadDistance() < injector_.HSOIStart() && !injector_.injectionSet())
    {
        injector_.injectionSet() = true;
        injector_.setInjection(engineTime_.value());
    }
    
    if(injector_.injectionSet())
    {
        injector_.update(*this);
    }
    Info << "POST: max(sMass) = " << max(sMass_) << ", min(sMass) = " << min(sMass_) << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
