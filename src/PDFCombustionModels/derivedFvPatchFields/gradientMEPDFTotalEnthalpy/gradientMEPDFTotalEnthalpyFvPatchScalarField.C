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

#include "zeroGradientFvPatchFields.H"
#include "gradientMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "gradientMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"
#include "thermoPhysicsTypes.H"


// * * * * * * * * * * * * * Private member functions   * * * * * * * * * * //

void Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::setFieldNames()
{

    //Info << "setFieldNames()" << endl;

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

    pMomName_ = "pMEPDF" + Foam::name(sfIndex);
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

Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::
gradientMEPDFTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(p, iF)
{}


Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::
gradientMEPDFTotalEnthalpyFvPatchScalarField
(
    const gradientMEPDFTotalEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedGradientFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::
gradientMEPDFTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFvPatchScalarField(p, iF, dict)
{}


Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::
gradientMEPDFTotalEnthalpyFvPatchScalarField
(
    const gradientMEPDFTotalEnthalpyFvPatchScalarField& tppsf
)
:
    fixedGradientFvPatchScalarField(tppsf)
{}


Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::
gradientMEPDFTotalEnthalpyFvPatchScalarField
(
    const gradientMEPDFTotalEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::updateCoeffs()
{

    setFieldNames();

    //Info << "gradientMEPDFTotalEnthalpyFvPatchScalarField::updateCoeffs()" << endl;

    if (updated())
    {
        return;
    }

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    //Info << "1" << endl;

    const label patchi = patch().index();

    const scalarField& pw = thermo.p().boundaryField()[patchi];
    const volScalarField& p = thermo.p();

    //Info << "2" << endl;

    const volScalarField& Tsf = db().lookupObject<volScalarField>(TName_);

    //Info << "gradientMEPDFTotalEnthalpyFvPatchScalarField, Tsf max = " << max(Tsf).value() << ", min = " << min(Tsf).value() << endl;

    //Info << "3" << endl;

    const volScalarField& Cpw = db().lookupObject<volScalarField>(CpName_);

    //Info << "gradientMEPDFTotalEnthalpyFvPatchScalarField, Cpw max = " << max(Cpw).value() << ", min = " << min(Cpw).value() << endl;

    //Info << "4" << endl;

    const volScalarField& pMom = db().lookupObject<volScalarField>(pMomName_);

    //Info << "gradientMEPDFTotalEnthalpyFvPatchScalarField, pMom max = " << max(pMom).value() << ", min = " << min(pMom).value() << endl;

    //Info << "5" << endl;

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(Tsf.boundaryField()[patchi]);

    Tw.evaluate();

    //Info << "gradientMEPDFTotalEnthalpyFvPatchScalarField, Tw max = " << max(Tw) << ", min = " << min(Tw) << endl;

    //Info << "6" << endl;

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

    //Info << "7" << endl;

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

    //Info << "8" << endl;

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

    //Info << "9" << endl;

    scalarField hw(Yi[0].size());
    scalarField hwCells(YiCells[0].size());
    scalarField pwMom(Yi[0].size());
    scalarField pwCells(YiCells[0].size());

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
        pwCells[facei] = pMom[celli];
    }

    //Info << "max hw = " << max(hw) << ", min hw = " << min(hw) << endl;
    //Info << "max hwCells = " << max(hwCells) << ", min hwCells = " << min(hwCells) << ", size = " << hwCells.size() << endl;
    //Info << "max pwMom = " << max(pwMom) << ", min pwMom = " << min(pwMom) << endl;
    //Info << "max pwCells = " << max(pwCells) << ", min pwCells = " << min(pwCells) << ", size = " << pwCells.size() << endl;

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
        gradient() = Cpw.boundaryField()[patchi]*Tw.snGrad()
        + patch().deltaCoeffs()*
        (
            hw*pwMom
          - hwCells*pwCells
        );
    }
    else
    {
        gradient() = Cpw.boundaryField()[patchi]*Tw.snGrad()
        + patch().deltaCoeffs()*
        (
            hw
          - hwCells
        );
    }

    // Info << "max gradient = " << max(gradient())  << ", min gradient = " << min(gradient()) << endl;

    fixedGradientFvPatchScalarField::updateCoeffs();

/*
    const basicThermo& thermo = basicThermo::lookupThermo(*this);
    const label patchi = patch().index();

    fvPatchScalarField& Tp =
        const_cast<fvPatchScalarField&>(thermo.T().boundaryField()[patchi]);

    Tp.evaluate();

    if
    (
        isA<zeroGradientFvPatchScalarField>(Tp)
     || isA<fixedGradientFvPatchScalarField>(Tp)
    )
    {
        gradient() =
            thermo.Cpv(Tp, patchi)*Tp.snGrad()
          + patch().deltaCoeffs()*
            (
                thermo.he(Tp, patchi)
              - thermo.he(Tp, patch().faceCells())
            );
    }
    else if (isA<gradientMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField>(Tp))
    {
        gradientMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField& Tg =
            refCast<gradientMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField>(Tp);

        gradient() = Tg.heGradient();
    }
    else
    {
        FatalErrorInFunction
            << "Temperature boundary condition not recognised."
            << "A " << typeName << " condition for energy must be used with a "
            << zeroGradientFvPatchScalarField::typeName << ", "
            << fixedGradientFvPatchScalarField::typeName << " or "
            << gradientMEPDFTotalEnthalpyCalculatedTemperatureFvPatchScalarField::typeName
            << " condition for temperature."
            << exit(FatalError);
    }

*/

}


void Foam::gradientMEPDFTotalEnthalpyFvPatchScalarField::write(Ostream& os) const
{
    fixedGradientFvPatchScalarField::write(os);
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        gradientMEPDFTotalEnthalpyFvPatchScalarField
    );
}

// ************************************************************************* //
