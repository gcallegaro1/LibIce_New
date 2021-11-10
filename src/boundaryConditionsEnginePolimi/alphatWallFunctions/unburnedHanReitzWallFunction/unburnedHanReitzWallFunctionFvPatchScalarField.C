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

#include "unburnedHanReitzWallFunctionFvPatchScalarField.H"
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

void unburnedHanReitzWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "unburnedHanReitzWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

unburnedHanReitzWallFunctionFvPatchScalarField::
unburnedHanReitzWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    C1_(2.1),
    C2_(2.5),
    Cmu_(0.09),
    kappa_(0.41),
    E_(9.8),
    cHeat_(1.0)
{
    checkType();
}


unburnedHanReitzWallFunctionFvPatchScalarField::
unburnedHanReitzWallFunctionFvPatchScalarField
(
    const unburnedHanReitzWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    C1_(ptf.C1_),
    C2_(ptf.C2_),
    Cmu_(ptf.Cmu_),
    kappa_(ptf.kappa_),
    E_(ptf.E_),
    cHeat_(ptf.cHeat_)
{}


unburnedHanReitzWallFunctionFvPatchScalarField::
unburnedHanReitzWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    C1_(dict.lookupOrDefault<scalar>("C1", 2.1)),
    C2_(dict.lookupOrDefault<scalar>("C2", 2.5)),
    Cmu_(dict.lookupOrDefault<scalar>("Cmu", 0.09)),
    kappa_(dict.lookupOrDefault<scalar>("kappa", 0.41)),
    E_(dict.lookupOrDefault<scalar>("E", 9.8)),
    cHeat_(dict.lookupOrDefault<scalar>("cHeat", 1.0))
{
    checkType();
}


unburnedHanReitzWallFunctionFvPatchScalarField::
unburnedHanReitzWallFunctionFvPatchScalarField
(
    const unburnedHanReitzWallFunctionFvPatchScalarField& awfpsf
)
:
    fixedValueFvPatchScalarField(awfpsf),
    C1_(awfpsf.C1_),
    C2_(awfpsf.C2_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_)
{
    checkType();
}


unburnedHanReitzWallFunctionFvPatchScalarField::
unburnedHanReitzWallFunctionFvPatchScalarField
(
    const unburnedHanReitzWallFunctionFvPatchScalarField& awfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(awfpsf, iF),
    C1_(awfpsf.C1_),
    C2_(awfpsf.C2_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void unburnedHanReitzWallFunctionFvPatchScalarField::updateCoeffs()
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


    const volScalarField& Cp =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Cpu")
        );

    scalarField cpw = Cp.boundaryField()[patchI];
    scalarField cpCell = Cp.boundaryField()[patchI].patchInternalField();

    const volScalarField& T =
        const_cast<volScalarField&>
        (
            db().lookupObject<volScalarField>("Tu")
        );

    const fvPatchScalarField& Tw =
        T.boundaryField()[patchI];

    const scalarField delT(Tw.patchInternalField() - Tw);
    const scalarField Tcell(Tw.patchInternalField());


    scalarField dh(delT.size(), 0.0);

    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hu");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        dh = hw.snGrad();

    }

    // Populate boundary values
    forAll(alphatw, faceI)
    {
        label faceCellI = patch().faceCells()[faceI];

        scalar uTau = Cmu25*sqrt(k[faceCellI]);

        scalar yPlus = uTau*y[faceI]/(muCell[faceI]/rhoCell[faceI]);

        // Molecular Prandtl number
        scalar Pr = muw[faceI]/alphaw[faceI];

        // Evaluate new effective thermal diffusivity

        scalar alphaEff =
                            rhoCell[faceI] * uTau * Tcell[faceI] * cpCell[faceI]
                            //*
                            //(0.5 * (Tcell[faceI] + Tw[faceI]) / Tcell[faceI] )
                            *
                            (
                                log
                                (
                                    Tcell[faceI]/Tw[faceI]
                                )
                                /
                                (-dh[faceI] + VSMALL)
                            )
                            /
                            (C1_ * log(yPlus) + C2_) ;


        alphaEff = max(0.0, alphaEff);

        // Update turbulent thermal diffusivity
        alphatw[faceI] = max(0.0, alphaEff - alphaw[faceI]);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void unburnedHanReitzWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("C1") << C1_ << token::END_STATEMENT << nl;
    os.writeKeyword("C2") << C2_ << token::END_STATEMENT << nl;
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
    unburnedHanReitzWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
