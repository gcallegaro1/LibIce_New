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

#include "unburnedHuhChangWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"
#include "thermophysicalTransportModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"
#include "wallFvPatch.H"
#include "fvc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void unburnedHuhChangWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "unburnedHuhChangWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

unburnedHuhChangWallFunctionFvPatchScalarField::
unburnedHuhChangWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    C1_(2.075),
    C2_(3.9),
    yPlusSwitch_(13.2),
    Cmu_(0.09),
    kappa_(0.41),
    E_(9.8),
    cHeat_(1.0),
    includeDpDt_(true)
{
    checkType();
}


unburnedHuhChangWallFunctionFvPatchScalarField::
unburnedHuhChangWallFunctionFvPatchScalarField
(
    const unburnedHuhChangWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    C1_(ptf.C1_),
    C2_(ptf.C2_),
    yPlusSwitch_(ptf.yPlusSwitch_),
    Cmu_(ptf.Cmu_),
    kappa_(ptf.kappa_),
    E_(ptf.E_),
    cHeat_(ptf.cHeat_),
    includeDpDt_(ptf.includeDpDt_)
{}


unburnedHuhChangWallFunctionFvPatchScalarField::
unburnedHuhChangWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),

    C1_(dict.lookupOrDefault<scalar>("C1", 2.075)),
    C2_(dict.lookupOrDefault<scalar>("C2", 3.9)),
    yPlusSwitch_(dict.lookupOrDefault<scalar>("yPlusSwitch", 13.2)),
    Cmu_(dict.lookupOrDefault<scalar>("Cmu", 0.09)),
    kappa_(dict.lookupOrDefault<scalar>("kappa", 0.41)),
    E_(dict.lookupOrDefault<scalar>("E", 9.8)),
    cHeat_(dict.lookupOrDefault<scalar>("cHeat", 1.0)),
    includeDpDt_(dict.lookupOrDefault<Switch>("includeDpDt", true))
{
    checkType();
}


unburnedHuhChangWallFunctionFvPatchScalarField::
unburnedHuhChangWallFunctionFvPatchScalarField
(
    const unburnedHuhChangWallFunctionFvPatchScalarField& awfpsf
)
:
    fixedValueFvPatchScalarField(awfpsf),
    C1_(awfpsf.C1_),
    C2_(awfpsf.C2_),
    yPlusSwitch_(awfpsf.yPlusSwitch_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_),
    includeDpDt_(awfpsf.includeDpDt_)
{
    checkType();
}


unburnedHuhChangWallFunctionFvPatchScalarField::
unburnedHuhChangWallFunctionFvPatchScalarField
(
    const unburnedHuhChangWallFunctionFvPatchScalarField& awfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(awfpsf, iF),
    C1_(awfpsf.C1_),
    C2_(awfpsf.C2_),
    yPlusSwitch_(awfpsf.yPlusSwitch_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_),
    includeDpDt_(awfpsf.includeDpDt_)

{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void unburnedHuhChangWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const label patchI = patch().index();

    const thermophysicalTransportModel& ttm =
        db().lookupObject<thermophysicalTransportModel>
        (
            IOobject::groupName
            (
                thermophysicalTransportModel::typeName,
                internalField().group()
            )
        );

    const compressibleMomentumTransportModel& turbModel =
        ttm.momentumTransport();
  //  const fluidThermo&  thermo = rasModel.thermo();

    volScalarField DpDt = fvc::ddt(ttm.thermo().p()); 

    const scalar Cmu25 = pow025(Cmu_);
    const fvPatchScalarField& y = turbModel.y()[patchI];

    const volScalarField& mu =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("muu")
        );

    const fvPatchScalarField& muw = mu.boundaryField()[patchI];

    const volScalarField& alpha =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("alphau")
        );

    const fvPatchScalarField& alphaw = alpha.boundaryField()[patchI];

    fvPatchScalarField& alphatw = *this;

    const volScalarField& k = turbModel.k()();

    const volScalarField& rho =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("rhou")
        );

    const fvPatchScalarField& rhow = rho.boundaryField()[patchI];
    tmp<scalarField> rhoCell = rhow.patchInternalField();

    const volScalarField& T =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Tu")
        );

    const fvPatchScalarField& Tw = T.boundaryField()[patchI];
    tmp<scalarField> Tcell = Tw.patchInternalField();
    tmp<scalarField> delT = Tw - Tw.patchInternalField();

    scalarField cpCell2(this->size(),0.0);

  //  const scalarField& pw = thermo.p().boundaryField()[patchI];

    const volScalarField& Cp =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Cpu")
        );

    scalarField cpw = Cp.boundaryField()[patchI];

    const labelUList& patchCells = this->patch().faceCells();

    forAll(cpCell2, faceI)
    {
        //cpCell2[faceI] = cpw[faceI];
        cpCell2[faceI] = Cp[patchCells[faceI]];
    }

    const fvPatchScalarField& dpdtw =
        DpDt.boundaryField()[patchI];

    scalar dpdtAveraged = DpDt.weightedAverage(DpDt.mesh().V()).value();

    scalar A = 0;
    scalar B = 0;
    scalar C = 0;

    // Populate boundary values
    forAll(alphatw, faceI)
    {
        label faceCellI = patch().faceCells()[faceI];

        scalar uTau = Cmu25*sqrt(k[faceCellI]);

        scalar yPlus = uTau*y[faceI]/(muw[faceI]/rhow[faceI]);

        // Molecular Prandtl number
        scalar Pr = muw[faceI]/alphaw[faceI];
        scalar nu = muw[faceI]/rhow[faceI];

        scalar alphaEff = 0.0;

        if(yPlus < 13.2)
        {
            A = rhoCell()[faceI] * cpCell2[faceI] * uTau * delT()[faceI];
            B = Pr * yPlus;
            C = 0.5 * Pr * sqr(yPlus) * dpdtAveraged * nu/uTau;

            if(!includeDpDt_)
            {
                C = 0.0;
            }

            alphaEff = (A - C)/B * y[faceI] / (cpw[faceI] * (delT()[faceI] + SMALL));
        }
        else
        {
            A = rhoCell()[faceI] * cpCell2[faceI] * uTau * delT()[faceI];
            B = 13.2 * Pr + 2.195 * log(yPlus) - 5.66;
            C = (87.12 * Pr + 2.195 * yPlus - 28.98) * dpdtAveraged * nu/uTau;

            if(!includeDpDt_)
            {
                C = 0.0;
            }

            alphaEff = (A - C)/B * y[faceI] / (cpw[faceI] * (delT()[faceI] + SMALL));

        }

        alphaEff *= cHeat_;

        // Update turbulent thermal diffusivity
        alphatw[faceI] = max(0.0, alphaEff - alphaw[faceI]);

/*
        if(Pstream::master() && faceI == 0)
        {
            Pout << "unburned, " << patch().name() << ", faceCelliU = " << faceCellI << endl;
            Pout << "unburned, " << patch().name() << ", uTauU = " << uTau << endl;
            Pout << "unburned, " << patch().name() << ", yPlusU = " << yPlus << endl;
            Pout << "unburned, " << patch().name() << ", PrU = " << Pr << endl;
            Pout << "unburned, " << patch().name() << ", nuU = " << nu << endl;
            Pout << "unburned, " << patch().name() << ", alphaEffU = " << alphaEff << endl;
            Pout << "unburned, " << patch().name() << ", alphaEffU/cHeat = " << alphaEff/cHeat_ << endl;
            Pout << "unburned, " << patch().name() << ", alphawU = " << alphaw[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", AU = " << A << endl;
            Pout << "unburned, " << patch().name() << ", BU = " << B << endl;
            Pout << "unburned, " << patch().name() << ", CU = " << C << endl;
            Pout << "unburned, " << patch().name() << ", dpdtAveragedU = " << dpdtAveraged << endl;
            Pout << "unburned, " << patch().name() << ", delTU = " << delT()[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", yU = " << y[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", cpwU = " << cpw[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", alphatU = " << alphatw[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", CpU = " << cpCell2[faceI] << endl;
            Pout << "unburned, " << patch().name() << ", expr1U = " << (A - C)/B * y[faceI] / (cpCell2[faceI] * (delT()[faceI] + SMALL)) << endl;
        }
*/
    }

    fixedValueFvPatchField<scalar>::updateCoeffs();

}


void unburnedHuhChangWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("C1") << C1_ << token::END_STATEMENT << nl;
    os.writeKeyword("C2") << C2_ << token::END_STATEMENT << nl;
    os.writeKeyword("yPlusSwitch") << yPlusSwitch_ << token::END_STATEMENT << nl;
    os.writeKeyword("Cmu") << Cmu_ << token::END_STATEMENT << nl;
    os.writeKeyword("kappa") << kappa_ << token::END_STATEMENT << nl;
    os.writeKeyword("E") << E_ << token::END_STATEMENT << nl;
    os.writeKeyword("cHeat") << cHeat_ << token::END_STATEMENT << nl;
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    unburnedHuhChangWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
