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

#include "mixedMomentEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"


// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::mixedMomentEnthalpyFvPatchScalarField::setFieldNames()
{
    label momIndex = -1;
    bool found = false;
    while(!found)
    {
        momIndex++;
        word curName = "pMomPhs" + Foam::name(momIndex);
        if(this->internalField().name() == curName)
        {
            found = true;
        }
    }

    CpName_ = "pMomCpM" + Foam::name(momIndex);

    TName_ = "pMomTM" + Foam::name(momIndex);

    pMomName_ = "pMom" + Foam::name(momIndex);

    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    label nSpecies = thermo.composition().Y().size();

    YNames_.setSize(nSpecies);

    forAll(YNames_, kk)
    {
        YNames_[kk] = "pMom" + thermo.composition().Y()[kk].name() + "M" + Foam::name(momIndex);
    }

}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::mixedMomentEnthalpyFvPatchScalarField::mixedMomentEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF)
{

    setFieldNames();

    valueFraction() = 0.0;
    refValue() = 0.0;
    refGrad() = 0.0;

}


Foam::mixedMomentEnthalpyFvPatchScalarField::mixedMomentEnthalpyFvPatchScalarField
(
    const mixedMomentEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper)
{
    setFieldNames();
}


Foam::mixedMomentEnthalpyFvPatchScalarField::mixedMomentEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict)
{
    setFieldNames();
}


Foam::mixedMomentEnthalpyFvPatchScalarField::mixedMomentEnthalpyFvPatchScalarField
(
    const mixedMomentEnthalpyFvPatchScalarField& tppsf
)
:
    mixedFvPatchScalarField(tppsf)
{
    setFieldNames();
}


Foam::mixedMomentEnthalpyFvPatchScalarField::mixedMomentEnthalpyFvPatchScalarField
(
    const mixedMomentEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(tppsf, iF)
{
    setFieldNames();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::mixedMomentEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }
    
    Info << "setFieldNames pre" << endl;
    setFieldNames();
    Info << "setFieldNames POST" << endl;

    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    const label patchi = patch().index();

    const scalarField& pw = thermo.p().boundaryField()[patchi];
    const volScalarField& p = thermo.p();
    
    Info << "T name" << endl;
    const volScalarField& Tsf = db().lookupObject<volScalarField>(TName_);

    Info << "Cp name" << endl;
    const volScalarField& Cpw = db().lookupObject<volScalarField>(CpName_);

    mixedFvPatchScalarField& Tw = refCast<mixedFvPatchScalarField>
    (
        const_cast<fvPatchScalarField&>(Tsf.boundaryField()[patchi])
    );

    Tw.evaluate();

    valueFraction() = Tw.valueFraction();

    const volScalarField& pMomi = db().lookupObject<volScalarField>(pMomName_);
    fvPatchScalarField& pMomiw =
        const_cast<fvPatchScalarField&>(pMomi.boundaryField()[patchi]);
    pMomiw.evaluate();

    PtrList<scalarField> Yi(YNames_.size());

    forAll(Yi, kk)
    {

        const volScalarField& Ytmp = db().lookupObject<volScalarField>(YNames_[kk]);

        Yi.set
        (
            kk,
            new scalarField(Ytmp.boundaryField()[patchi])
        );

    }

    PtrList<scalarField> YiCells(YNames_.size());

    forAll(YiCells, kk)
    {

        const volScalarField& Ytmp = db().lookupObject<volScalarField>(YNames_[kk]);

        YiCells.set
        (
            kk,
            new scalarField(Ytmp.boundaryField()[patchi].patchInternalField())
        );

    }


    PtrList<gasHThermoPhysics> gasProperties(Yi.size());

    forAll(gasProperties, i)
    {
        gasProperties.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (thermo).specieThermos()[i]
            )
        );
    }

    scalarField hw(Yi[0].size());
    scalarField hwCells(YiCells[0].size());

    forAll(hwCells, facei)
    {
        label celli = patch().faceCells()[facei];
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(YiCells, ns)
        {
            mixture += YiCells[ns][facei] * gasProperties[ns];
        }
        scalar Ti = Tsf[celli];
        scalar pi = p[celli];
        hwCells[facei] = mixture.Hs(pi, Ti);
    }

    forAll(hw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Yi, ns)
        {
            mixture += Yi[ns][facei] * gasProperties[ns];
        }
        hw[facei] = mixture.Hs(pw[facei], Tw[facei]);
    }


    {
        refValue() = pMomiw * hw;
        refGrad() = pMomiw * Cpw.boundaryField()[patchi]*Tw.refGrad()
        + pMomiw * patch().deltaCoeffs()*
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
        mixedMomentEnthalpyFvPatchScalarField
    );
}


// ************************************************************************* //
