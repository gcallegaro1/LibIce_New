/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::mixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF)
{
    valueFraction() = 0.0;
    refValue() = 0.0;
    refGrad() = 0.0;


    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }
}


Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::mixedTotalUnburntEnthalpyFvPatchScalarField
(
    const mixedTotalUnburntEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }
}


Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::mixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict)
{


    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }
}


Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::mixedTotalUnburntEnthalpyFvPatchScalarField
(
    const mixedTotalUnburntEnthalpyFvPatchScalarField& tppsf
)
:
    mixedFvPatchScalarField(tppsf)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }
}


Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::mixedTotalUnburntEnthalpyFvPatchScalarField
(
    const mixedTotalUnburntEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(tppsf, iF)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::mixedTotalUnburntEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    const label patchi = patch().index();


    volScalarField& Tu = const_cast<volScalarField&>
    (
        thermo.p().mesh().lookupObject<volScalarField>("Tu")
    );

    mixedFvPatchScalarField& Tw = refCast<mixedFvPatchScalarField>
    (
        const_cast<fvPatchScalarField&>(Tu.boundaryField()[patchi])
    );

    Tw.evaluate();


    const scalarField& pw = thermo.p().boundaryField()[patchi];
    const volScalarField& p = thermo.p();

    valueFraction() = Tw.valueFraction();

    //scalarField hw = bthermo.he(pw, Tw, patchi);
    //scalarField hwCells = bthermo.he(pw, Tw, patch().faceCells());

    scalarField hw = bthermo.he(Tw, patchi);
    scalarField hwCells = bthermo.he(Tw, patch().faceCells());
    scalarField Cpu = thermo.Cp(Tw, patchi);

    const PtrList<volScalarField>& Y = thermo.composition().Y();

    PtrList<volScalarField> Yunburnt(Y.size());

    forAll(Yunburnt, ns)
    {
            
        Yunburnt.set
        (
            ns,
            const_cast<volScalarField&>
            (
                thermo.p().mesh().lookupObject<volScalarField>(Y[ns].name()+"unburnt")
            )        
        );  

    }


    forAll(hwCells, facei)
    {
        label celli = patch().faceCells()[facei];
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        forAll(Yunburnt, ns)
        {
            mixture += Yunburnt[ns][celli] * gasProperties_[ns];
        }
        scalar Ti = Tu[celli];
        scalar pi = p[celli];
        hwCells[facei] = mixture.Hs(pi, Ti) + mixture.Hf();
        Cpu[facei] = mixture.Cp(pi, Ti);
    }

    forAll(hw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        forAll(Yunburnt, ns)
        {
            mixture += Yunburnt[ns].boundaryField()[patchi][facei]  * gasProperties_[ns];
        }
        hw[facei] = mixture.Hs(pw[facei], Tw[facei]) + mixture.Hf();
    }


    {
        refValue() = hw;
//        refGrad() = thermo.Cp(Tw, patchi)*Tw.refGrad()
        refGrad() = Cpu*Tw.refGrad()
        + patch().deltaCoeffs()*
         (
            hw
          - hwCells
         );
    }

    mixedFvPatchScalarField::updateCoeffs();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        mixedTotalUnburntEnthalpyFvPatchScalarField
    );
}


// ************************************************************************* //
