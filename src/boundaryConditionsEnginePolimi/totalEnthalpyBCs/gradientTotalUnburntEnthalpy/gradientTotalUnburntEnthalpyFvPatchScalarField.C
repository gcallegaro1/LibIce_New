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

#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::gradientTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(p, iF)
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


Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::gradientTotalUnburntEnthalpyFvPatchScalarField
(
    const gradientTotalUnburntEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedGradientFvPatchScalarField(ptf, p, iF, mapper)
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


Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::gradientTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFvPatchScalarField(p, iF, dict)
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


Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::gradientTotalUnburntEnthalpyFvPatchScalarField
(
    const gradientTotalUnburntEnthalpyFvPatchScalarField& tppsf
)
:
    fixedGradientFvPatchScalarField(tppsf)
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


Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::gradientTotalUnburntEnthalpyFvPatchScalarField
(
    const gradientTotalUnburntEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(tppsf, iF)
{


    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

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

void Foam::gradientTotalUnburntEnthalpyFvPatchScalarField::updateCoeffs()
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

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(Tu.boundaryField()[patchi]);

    Tw.evaluate();

    const scalarField& pw = thermo.p().boundaryField()[patchi];
    const volScalarField& p = thermo.p();

    //scalarField hw = bthermo.he(pw, Tw, patchi);
    //scalarField hwCells = bthermo.he(pw, Tw, patch().faceCells());
    scalarField hw = bthermo.he(Tw, patchi);
    scalarField hwCells = bthermo.he(Tw, patch().faceCells());
    //scalarField Cpu = thermo.Cp(pw, Tw, patchi);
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
        forAll(Y, ns)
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
        forAll(Y, ns)
        {
            mixture += Yunburnt[ns].boundaryField()[patchi][facei] * gasProperties_[ns];
        }
        hw[facei] = mixture.Hs(pw[facei], Tw[facei]) + mixture.Hf();
    }

//    gradient() = thermo.Cp(Tw, patchi)*Tw.snGrad()
    gradient() = Cpu*Tw.snGrad()
    + patch().deltaCoeffs()*
    (
        hw
      - hwCells
    );

    fixedGradientFvPatchScalarField::updateCoeffs();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        gradientTotalUnburntEnthalpyFvPatchScalarField
    );
}


// ************************************************************************* //
