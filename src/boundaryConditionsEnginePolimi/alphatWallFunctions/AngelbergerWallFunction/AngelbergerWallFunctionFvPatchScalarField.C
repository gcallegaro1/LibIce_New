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

#include "AngelbergerWallFunctionFvPatchScalarField.H"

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

void AngelbergerWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "AngelbergerWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

AngelbergerWallFunctionFvPatchScalarField::
AngelbergerWallFunctionFvPatchScalarField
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


AngelbergerWallFunctionFvPatchScalarField::
AngelbergerWallFunctionFvPatchScalarField
(
    const AngelbergerWallFunctionFvPatchScalarField& ptf,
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


AngelbergerWallFunctionFvPatchScalarField::
AngelbergerWallFunctionFvPatchScalarField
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


AngelbergerWallFunctionFvPatchScalarField::
AngelbergerWallFunctionFvPatchScalarField
(
    const AngelbergerWallFunctionFvPatchScalarField& awfpsf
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


AngelbergerWallFunctionFvPatchScalarField::
AngelbergerWallFunctionFvPatchScalarField
(
    const AngelbergerWallFunctionFvPatchScalarField& awfpsf,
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

void AngelbergerWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {        
        return;
    }

    //Info << "Name, B.C. = " << patch().name() << endl;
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

    const scalarField& muw = turbModel.mu()().boundaryField()[patchI];
    scalarField muCell = turbModel.mu()().boundaryField()[patchI].patchInternalField();

    const scalarField& mutw = turbModel.mut()().boundaryField()[patchI];

    const scalarField Tcell =
        ttm.thermo().T().boundaryField()[patchI].patchInternalField();  

    const scalarField& alphaw = ttm.thermo().alpha().boundaryField()[patchI];
    scalarField alphaCell = ttm.thermo().alpha().boundaryField()[patchI].patchInternalField();

    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();

    const scalarField& rhow = turbModel.rho().boundaryField()[patchI];

    scalarField rhoCell = turbModel.rho().boundaryField()[patchI].patchInternalField();

    const scalarField delta = patch().deltaCoeffs();

    const fvPatchScalarField& Tw =
        ttm.thermo().T().boundaryField()[patchI];

    const scalarField delT(Tcell - Tw);

    //scalarField cpw = ttm.thermo().Cp()().boundaryField()[patchI];
    //scalarField cpCell = ttm.thermo().Cp()().boundaryField()[patchI].patchInternalField();
    //scalarField cvCell = ttm.thermo().Cv()().boundaryField()[patchI].patchInternalField();

    //scalarField cpCell = ttm.thermo().Cp(Tw.patchInternalField(),patchI);
    //scalarField cvCell = ttm.thermo().Cv(Tw.patchInternalField(),patchI);

    //scalarField CpByCv = cpCell/cvCell;

    scalarField cpCell = ttm.thermo().Cp(Tcell, patchI);    

    scalarField dh(delT.size(), 0.0);
    scalarField dT(delT.size(), 0.0);
    scalarField alphaTot(delT.size(), 0.0);

    bool foundEntropy = db().foundObject<volScalarField>("entropy");

    if(db().foundObject<volScalarField>("hs"))
    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hs");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        const scalarField& hCell = hs.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
    }
    else if(db().foundObject<volScalarField>("ha"))
    {
        const volScalarField& hs = db().lookupObject<volScalarField>("ha");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        const scalarField& hCell = hs.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
    }
    else
    {
        const volScalarField& h = db().lookupObject<volScalarField>("h");
        const fvPatchScalarField& hw = h.boundaryField()[patchI];
        const scalarField& hCell = h.boundaryField()[patchI].patchInternalField();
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
        
        alphaEff *= cHeat_;

        alphatw[faceI] = max(0, alphaEff);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void AngelbergerWallFunctionFvPatchScalarField::write(Ostream& os) const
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
    AngelbergerWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
