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

#include "mixedMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::setFieldNames()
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

Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::
mixedMEPDFTotalEnthalpyFvPatchScalarField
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
}


Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::
mixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const mixedMEPDFTotalEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::
mixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict)
{}


Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::
mixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const mixedMEPDFTotalEnthalpyFvPatchScalarField& tppsf
)
:
    mixedFvPatchScalarField(tppsf)
{}


Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::
mixedMEPDFTotalEnthalpyFvPatchScalarField
(
    const mixedMEPDFTotalEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField::updateCoeffs()
{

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
    const volScalarField& p = thermo.p();

    const volScalarField& Tsf = db().lookupObject<volScalarField>(TName_);

    const volScalarField& Cpw = db().lookupObject<volScalarField>(CpName_);

    const volScalarField& pMom = db().lookupObject<volScalarField>(momentName_);

    mixedFvPatchScalarField& Tw = refCast<mixedFvPatchScalarField>
    (
        const_cast<fvPatchScalarField&>(Tsf.boundaryField()[patchi])
    );

    Tw.evaluate();

    valueFraction() = Tw.valueFraction();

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
    scalarField pwMom(Yi[0].size());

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
        //hwCells[facei] = mixture.Hs(pi, Ti);
        hwCells[facei] = mixture.Ha(pi, Ti);
        pwMom[facei] = pMom.boundaryField()[patchi][facei];
    }

    forAll(hw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Yi, ns)
        {
            mixture += Yi[ns][facei] * gasProperties[ns];
        }
        //hw[facei] = mixture.Hs(pw[facei], Tw[facei]);
        hw[facei] = mixture.Ha(pw[facei], Tw[facei]);
    }


    if(isMoment_)
    {
        refValue() = pwMom*hw;
        refGrad() = pMom.boundaryField()[patchi]*Cpw.boundaryField()[patchi]*Tw.refGrad()
        + patch().deltaCoeffs()*
         (
            hw
          - hwCells
         );
    }
    else
    {
        refValue() = hw;
        refGrad() = Cpw.boundaryField()[patchi]*Tw.refGrad()
        + patch().deltaCoeffs()*
         (
            hw
          - hwCells
         );
    }

    mixedFvPatchScalarField::updateCoeffs();

    /*
    if (updated())
    {
        return;
    }

    const basicThermo& thermo = basicThermo::lookupThermo(*this);
    const label patchi = patch().index();

    fvPatchScalarField& Tp =
        const_cast<fvPatchScalarField&>(thermo.T().boundaryField()[patchi]);

    if (isA<mixedFvPatchScalarField>(Tp))
    {
        mixedFvPatchScalarField& Tm =
            refCast<mixedFvPatchScalarField>(Tp);

        Tm.evaluate();

        valueFraction() = Tm.valueFraction();
        refValue() = thermo.he(Tm.refValue(), patchi);
        refGrad() =
            thermo.Cpv(Tm, patchi)*Tm.refGrad()
          + patch().deltaCoeffs()*
            (
                thermo.he(Tm, patchi)
              - thermo.he(Tm, patch().faceCells())
            );
    }
    else if (isA<mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField>(Tp))
    {
        mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField& Tm =
            refCast<mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField>(Tp);

        Tm.evaluate();

        valueFraction() = Tm.heValueFraction();
        refValue() = Tm.heRefValue();
        refGrad() = Tm.heRefGrad();
    }
    else
    {
        FatalErrorInFunction
            << "Temperature boundary condition not recognised."
            << "A " << typeName << " condition for energy must be used with a "
            << mixedFvPatchScalarField::typeName << " or "
            << mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField::typeName
            << " condition for temperature."
            << exit(FatalError);
    }

    mixedFvPatchScalarField::updateCoeffs();
    */
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        mixedMEPDFTotalEnthalpyFvPatchScalarField
    );
}

// ************************************************************************* //
