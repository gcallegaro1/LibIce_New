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

#include "unburnedAngelbergerWallFunctionFvPatchScalarField.H"
#include "thermophysicalTransportModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"
#include "wallFvPatch.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void unburnedAngelbergerWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "unburnedAngelbergerWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

unburnedAngelbergerWallFunctionFvPatchScalarField::
unburnedAngelbergerWallFunctionFvPatchScalarField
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
    maxYPlus_(GREAT)
{
    checkType();
}


unburnedAngelbergerWallFunctionFvPatchScalarField::
unburnedAngelbergerWallFunctionFvPatchScalarField
(
    const unburnedAngelbergerWallFunctionFvPatchScalarField& ptf,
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
    maxYPlus_(GREAT)
{}


unburnedAngelbergerWallFunctionFvPatchScalarField::
unburnedAngelbergerWallFunctionFvPatchScalarField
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
    maxYPlus_(dict.lookupOrDefault<scalar>("maxYPlus", GREAT))
{
    checkType();
}


unburnedAngelbergerWallFunctionFvPatchScalarField::
unburnedAngelbergerWallFunctionFvPatchScalarField
(
    const unburnedAngelbergerWallFunctionFvPatchScalarField& awfpsf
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
    maxYPlus_(awfpsf.maxYPlus_)
{
    checkType();
}


unburnedAngelbergerWallFunctionFvPatchScalarField::
unburnedAngelbergerWallFunctionFvPatchScalarField
(
    const unburnedAngelbergerWallFunctionFvPatchScalarField& awfpsf,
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
    maxYPlus_(awfpsf.maxYPlus_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void unburnedAngelbergerWallFunctionFvPatchScalarField::updateCoeffs()
{

/*
    if (updated())
    {
        return;
    }

    Info << "Name, B.C. = " << patch().name() << endl;
    const label patchI = patch().index();

    const RASModel& rasModel = db().lookupObject<RASModel>("RASProperties");
    const fluidThermo&  thermo = rasModel.thermo();
    
    const scalar Cmu25 = pow025(Cmu_);

    const scalarField& y = rasModel.y()[patchI];

    const scalarField& muw = rasModel.mu().boundaryField()[patchI];
    scalarField muCell = rasModel.mu().boundaryField()[patchI].patchInternalField();

    const scalarField& mutw = rasModel.mut()().boundaryField()[patchI];

    const scalarField& alphaw = rasModel.alpha().boundaryField()[patchI];
    scalarField alphaCell = rasModel.alpha().boundaryField()[patchI].patchInternalField();

    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = rasModel.k();
    const volScalarField& k = tk();

    const scalarField& rhow = rasModel.rho().boundaryField()[patchI];

    scalarField rhoCell = rasModel.rho().boundaryField()[patchI].patchInternalField();

    const scalarField delta = patch().deltaCoeffs();

    const volScalarField& T =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Tu")
        );

    const fvPatchScalarField& Tw =
        T.boundaryField()[patchI];

    const scalarField delT(Tw.patchInternalField() - Tw);
    const scalarField Tcell(Tw.patchInternalField());

    
    // -------------------------------------------------------------------------
    scalarField cpCell2(this->size(),0.0);

    const scalarField& pw = thermo.p().boundaryField()[patchI];
    
    scalarField cpw = thermo.Cp(pw,Tw,patchI);
    
    const labelUList& patchCells = this->patch().faceCells();

    const multiComponentMixture<gasHThermoPhysics>& mixture =
        dynamic_cast<const multiComponentMixture<gasHThermoPhysics>& >(thermo);
    
    forAll(cpCell2, faceI)
    {
        label celli = patchCells[faceI];
        cpCell2[faceI] =
            mixture.cellMixture(celli).Cp(thermo.p()[celli], Tcell[faceI]);
    }

    // -------------------------------------------------------------------------

    scalarField dh(delT.size(), 0.0);
    scalarField dT(delT.size(), 0.0);
    scalarField alphaTot(delT.size(), 0.0);

    bool foundEntropy = db().foundObject<volScalarField>("entropy");

    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hu");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        const scalarField& hCell = hs.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
    }


    scalarField qw(delT.size(), 0.0);

    scalarField qwLam = -alphaw * dh;

    scalarField alphat(delT.size(), 0.0);

    scalarField sCell(delT.size(), 0.0);
    scalarField sW(delT.size(), 0.0);

    if(foundEntropy)
    {
        Info << "found entropy" << endl;
        const volScalarField& entropy = db().lookupObject<volScalarField>("entropy");
        sCell = entropy.boundaryField()[patchI].patchInternalField();
        sW = entropy.boundaryField()[patchI];
    }

    // Populate boundary values
    forAll(alphatw, faceI)
    {
        label faceCellI = patch().faceCells()[faceI];

        scalar uTau = Cmu25*sqrt(k[faceCellI]);

        // cell values
        scalar yPlus = uTau*y[faceI]/(muCell[faceI]/rhoCell[faceI]);
        scalar Pr = muCell[faceI]/alphaCell[faceI];

        qw[faceI] = rhoCell[faceI] * uTau * (Tcell[faceI]-Tw[faceI]) * cpCell2[faceI];

        if(yPlus < yPlusSwitch_)
        {
            qw[faceI] /= (Pr * yPlus);
        }
        else
        {
            qw[faceI] /= (C1_ * log(yPlus) + C2_);
        }

        scalar qt = qw[faceI] - qwLam[faceI];

        scalar alphaEff = qt/(-dh[faceI] + VSMALL);

        alphatw[faceI] = max(0, alphaEff);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
*/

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

    const scalar Cmu25 = pow025(Cmu_);

    const scalarField& y = turbModel.y()[patchI];


    const volScalarField& mu =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("muu")
        );

    const fvPatchScalarField& muw = mu.boundaryField()[patchI];
    scalarField muCell = mu.boundaryField()[patchI].patchInternalField();

    const volScalarField& alpha =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("alphau")
        );

    const fvPatchScalarField& alphaw = alpha.boundaryField()[patchI];
    scalarField alphaCell = alpha.boundaryField()[patchI].patchInternalField();


    const scalarField& mutw = turbModel.mut()().boundaryField()[patchI];

    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();



    const volScalarField& rho =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("rhou")
        );

    const fvPatchScalarField& rhow = rho.boundaryField()[patchI];
    scalarField rhoCell = rhow.patchInternalField()();


    const scalarField delta = patch().deltaCoeffs();

    const volScalarField& T =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Tu")
        );

    const fvPatchScalarField& Tw =
        T.boundaryField()[patchI];

    const scalarField delT(Tw.patchInternalField() - Tw);
    const scalarField Tcell(Tw.patchInternalField());

    const volScalarField& Cp =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Cpu")
        );

    scalarField cpw = Cp.boundaryField()[patchI];
    scalarField cpCell = Cp.boundaryField()[patchI].patchInternalField();

    scalarField dh(delT.size(), 0.0);
    scalarField dT(delT.size(), 0.0);
    scalarField alphaTot(delT.size(), 0.0);

    bool foundEntropy = db().foundObject<volScalarField>("entropy");

    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hu");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        const scalarField& hCell = hs.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
    }


    scalarField qw(delT.size(), 0.0);

    scalarField qwLam = -alphaw * dh;

    scalarField alphat(delT.size(), 0.0);

    scalarField sCell(delT.size(), 0.0);
    scalarField sW(delT.size(), 0.0);

    if(foundEntropy)
    {
        Info << "found entropy" << endl;
        const volScalarField& entropy = db().lookupObject<volScalarField>("entropy");
        sCell = entropy.boundaryField()[patchI].patchInternalField();
        sW = entropy.boundaryField()[patchI];
    }

    // Populate boundary values
    forAll(alphatw, faceI)
    {
        label faceCellI = patch().faceCells()[faceI];

        scalar uTau = Cmu25*sqrt(k[faceCellI]);

        // cell values
        scalar yPlus = uTau*y[faceI]/(muCell[faceI]/rhoCell[faceI]);
        scalar Pr = muCell[faceI]/alphaCell[faceI];

        qw[faceI] = rhoCell[faceI] * uTau * (Tcell[faceI]-Tw[faceI]) * cpCell[faceI];

        if(yPlus < yPlusSwitch_)
        {
            qw[faceI] /= (Pr * yPlus);
        }
        else
        {
            qw[faceI] /= (C1_ * log(yPlus) + C2_);
        }

        scalar qt = qw[faceI] - qwLam[faceI];

        scalar alphaEff = qt/(-dh[faceI] + VSMALL);

        alphatw[faceI] = max(0, alphaEff);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
    
}


void unburnedAngelbergerWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("C1") << C1_ << token::END_STATEMENT << nl;
    os.writeKeyword("C2") << C2_ << token::END_STATEMENT << nl;
    os.writeKeyword("yPlusSwitch") << yPlusSwitch_ << token::END_STATEMENT << nl;
    os.writeKeyword("Cmu") << Cmu_ << token::END_STATEMENT << nl;
    os.writeKeyword("kappa") << kappa_ << token::END_STATEMENT << nl;
    os.writeKeyword("E") << E_ << token::END_STATEMENT << nl;
    os.writeKeyword("cHeat") << cHeat_ << token::END_STATEMENT << nl;
    os.writeKeyword("maxYPlus") << maxYPlus_ << token::END_STATEMENT << nl;
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    unburnedAngelbergerWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
