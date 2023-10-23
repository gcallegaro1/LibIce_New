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

#include "fixedSPDFTotalUnburntEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::setFieldNames()
{

    //Info << "name unburnt = " << this->internalField().name() << endl;
    //Pout << "name = " << this->internalField().name() << endl;
    
    label sfIndex = -1;
    bool found = false;
    while(!found)
    {
        sfIndex++;
        word curName = "spdfUnburntEnthalpysf" + Foam::name(sfIndex);
        word curNameOldTime = "spdfUnburntEnthalpysf" + Foam::name(sfIndex) + "_0";
        if
        (
            this->internalField().name() == curName
            ||
            this->internalField().name() == curNameOldTime
        )
        {
            found = true;
        }
    }

    CpName_ = "spdfCpusf" + Foam::name(sfIndex);

    TName_ = "spdfTusf" + Foam::name(sfIndex);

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
        YNames_[kk] = "spdf" + thermo.composition().Y()[kk].name() + "tracersf" + Foam::name(sfIndex);
    }

    //Info << "names found" << endl;
    
//    Info << "CpName_ = " << CpName_ << endl;
//    Info << "TName_ = " << TName_<< endl;
//    Info << "YNames_ = " << YNames_ << endl;

}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedSPDFTotalUnburntEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{}


Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedSPDFTotalUnburntEnthalpyFvPatchScalarField& tppsf
)
:
    fixedValueFvPatchScalarField(tppsf)
{}


Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedSPDFTotalUnburntEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    setFieldNames();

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

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(Ti.boundaryField()[patchi]);

    Tw.evaluate();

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
            mixture += Yi[ns][facei] * gasProperties[ns];
        }
        hw[facei] = mixture.Ha(pw[facei], Tw[facei]);
    }

    operator==(hw);

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        fixedSPDFTotalUnburntEnthalpyFvPatchScalarField
    );
}

// ************************************************************************* //
