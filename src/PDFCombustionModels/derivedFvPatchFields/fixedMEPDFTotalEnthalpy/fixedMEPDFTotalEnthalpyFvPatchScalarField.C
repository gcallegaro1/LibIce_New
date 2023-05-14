/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "addToRunTimeSelectionTable.H"
#include "fixedMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::setFieldNames()
{

    label sfIndex = -1;
    bool found = false;
    while(!found)
    {
        sfIndex++;
        word curNameh = "MEPDFh" + Foam::name(sfIndex);
        word curNameph = "pMEPDFh" + Foam::name(sfIndex);
        if
        (
            this->internalField().name() == curNameh
            ||
            this->internalField().name() == curNameph
        )
        {
            found = true;
            if(this->internalField().name() == curNameh)
            {
                isMoment_ = false;
            }
            else
            {
                isMoment_ = true;
            }
        }
    }

    CpName_ = "MEPDFh" + Foam::name(sfIndex);

    TName_ = "MEPDFT" + Foam::name(sfIndex);
    momentName_ = "pMEPDFh" + Foam::name(sfIndex);

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    label nSpecies = thermo.composition().Y().size();

    YNames_.setSize(nSpecies);

    forAll(YNames_, kk)
    {
        YNames_[kk] = "MEPDF" + thermo.composition().Y()[kk].name() + Foam::name(sfIndex);
    }

    //Info << "CpName_ = " << CpName_ << endl;
    //Info << "TName_ = " << TName_<< endl;
    //Info << "YNames_ = " << YNames_ << endl;
    //Info << "NAME = " << this->internalField().name() << endl;
    //Info << "moment = " << isMoment_ << endl;


}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::
fixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::
fixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fixedMEPDFTotalEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::
fixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{}


Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::
fixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fixedMEPDFTotalEnthalpyFvPatchScalarField& tppsf
)
:
    fixedValueFvPatchScalarField(tppsf)
{}


Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::
fixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fixedMEPDFTotalEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (updated())
    {
        return;
    }

    setFieldNames();
    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    const label patchi = patch().index();

    const scalarField& pw = thermo.p().boundaryField()[patchi];

    const volScalarField& pMom = db().lookupObject<volScalarField>(momentName_);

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
    scalarField pwMom(Yi[0].size());

    forAll(hw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Yi, ns)
        {
            mixture += Yi[ns][facei] * gasProperties[ns];
        }
        //hw[facei] = mixture.Hs(pw[facei], Tw[facei]);
        hw[facei] = mixture.Ha(pw[facei], Tw[facei]);
        pwMom[facei] = pMom.boundaryField()[patchi][facei];
    }

    if(isMoment_)
    {
        operator==(pwMom*hw);
    }
    else
    {
        operator==(hw);
    }

    fixedValueFvPatchScalarField::updateCoeffs();

/*
    const basicThermo& thermo = basicThermo::lookupThermo(*this);
    const label patchi = patch().index();

    fvPatchScalarField& Tp =
        const_cast<fvPatchScalarField&>(thermo.T().boundaryField()[patchi]);

    Tp.evaluate();

    operator==(thermo.he(Tp, patchi));

    fixedValueFvPatchScalarField::updateCoeffs();
*/
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        fixedMEPDFTotalEnthalpyFvPatchScalarField
    );
}

// ************************************************************************* //
