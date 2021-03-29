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

#include "fixedMomentEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::fixedMomentEnthalpyFvPatchScalarField::setFieldNames()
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

Foam::fixedMomentEnthalpyFvPatchScalarField::fixedMomentEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


Foam::fixedMomentEnthalpyFvPatchScalarField::fixedMomentEnthalpyFvPatchScalarField
(
    const fixedMomentEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::fixedMomentEnthalpyFvPatchScalarField::fixedMomentEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{}


Foam::fixedMomentEnthalpyFvPatchScalarField::fixedMomentEnthalpyFvPatchScalarField
(
    const fixedMomentEnthalpyFvPatchScalarField& tppsf
)
:
    fixedValueFvPatchScalarField(tppsf)
{}


Foam::fixedMomentEnthalpyFvPatchScalarField::fixedMomentEnthalpyFvPatchScalarField
(
    const fixedMomentEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fixedMomentEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    Info << "setFieldNames" << endl;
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

    const volScalarField& Ti = db().lookupObject<volScalarField>(TName_);
    const volScalarField& pMomi = db().lookupObject<volScalarField>(pMomName_);

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(Ti.boundaryField()[patchi]);
    Tw.evaluate();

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

    forAll(hw, facei)
    {

        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(Yi, ns)
        {
//            Pout << "Yi = " << Yi[ns][facei] << endl;
            mixture += Yi[ns][facei]/gasProperties[ns].W() * gasProperties[ns];
        }

//        Pout << "Yi = " << hw[facei]  << endl;
        hw[facei] = pMomiw[facei] * mixture.Hs(pw[facei], Tw[facei]);

    }

    operator==(hw);

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        fixedMomentEnthalpyFvPatchScalarField
    );
}

// ************************************************************************* //
