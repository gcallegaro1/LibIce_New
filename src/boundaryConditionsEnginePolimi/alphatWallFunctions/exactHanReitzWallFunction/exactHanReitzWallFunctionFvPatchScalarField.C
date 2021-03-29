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

#include "exactHanReitzWallFunctionFvPatchScalarField.H"

#include "turbulentFluidThermoModel.H"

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

void exactHanReitzWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "exactHanReitzWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

exactHanReitzWallFunctionFvPatchScalarField::
exactHanReitzWallFunctionFvPatchScalarField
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


exactHanReitzWallFunctionFvPatchScalarField::
exactHanReitzWallFunctionFvPatchScalarField
(
    const exactHanReitzWallFunctionFvPatchScalarField& ptf,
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


exactHanReitzWallFunctionFvPatchScalarField::
exactHanReitzWallFunctionFvPatchScalarField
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


exactHanReitzWallFunctionFvPatchScalarField::
exactHanReitzWallFunctionFvPatchScalarField
(
    const exactHanReitzWallFunctionFvPatchScalarField& awfpsf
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


exactHanReitzWallFunctionFvPatchScalarField::
exactHanReitzWallFunctionFvPatchScalarField
(
    const exactHanReitzWallFunctionFvPatchScalarField& awfpsf,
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

void exactHanReitzWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const label patchI = patch().index();

    const compressible::turbulenceModel& turbModel =
        db().lookupObject<compressible::turbulenceModel>
        (
            IOobject::groupName
            (
                compressible::turbulenceModel::propertiesName,
                dimensionedInternalField().group()
            )
        );


    const scalar Cmu25 = pow025(Cmu_);

    const scalarField& y = turbModel.y()[patchI];

    const scalarField& muw = turbModel.mu()().boundaryField()[patchI];
    scalarField muCell = turbModel.mu()().boundaryField()[patchI].patchInternalField();

    const scalarField& alphaw = turbModel.transport().alpha().boundaryField()[patchI];
    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();

    const scalarField& rhow = turbModel.rho().boundaryField()[patchI];

    scalarField rhoCell = turbModel.rho().boundaryField()[patchI].patchInternalField();

    scalarField cpw = turbModel.transport().Cp()().boundaryField()[patchI];
    scalarField cpCell = turbModel.transport().Cp()().boundaryField()[patchI].patchInternalField();

    const fvPatchScalarField& Tw =
        turbModel.transport().T().boundaryField()[patchI];

    const scalarField delT(Tw.patchInternalField() - Tw);
    const scalarField Tcell(Tw.patchInternalField());

    scalarField delta = patch().deltaCoeffs(); 
    scalarField dh(delT.size(), 0.0);
    scalarField dT(delT.size(), 0.0);

    if(db().foundObject<volScalarField>("hs"))
    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hs");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        const scalarField& hCell = hs.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
        dh = (hCell - hw)*delta;
        dT = (Tcell - Tw)*delta;
    }
    else
    {
        const volScalarField& h = db().lookupObject<volScalarField>("h");
        const fvPatchScalarField& hw = h.boundaryField()[patchI];
        const scalarField& hCell = h.boundaryField()[patchI].patchInternalField();
        dh = hw.snGrad();
        dT = Tw.snGrad();
        dh = (hCell - hw)*delta;
        dT = (Tcell - Tw)*delta;
    }
    
    // Populate boundary values
    forAll(alphatw, faceI)
    {
        label faceCellI = patch().faceCells()[faceI];

        scalar uTau = Cmu25*sqrt(k[faceCellI]);

//        scalar yPlus = uTau*y[faceI]/(muw[faceI]/rhow[faceI]);
        scalar yPlus = uTau*y[faceI]/(muCell[faceI]/rhoCell[faceI]);

        // Molecular Prandtl number
        scalar Pr = muw[faceI]/alphaw[faceI];

        // Evaluate new effective thermal diffusivity

 //       Info << "dh = " << dh[faceI] << ", delT = " << delT[faceI] << endl;




		scalar Tplus = 0;

		scalar c = .1 + Pr;
		scalar b = .025;
		scalar a = .012;

		scalar yPlusSwitch = 40.0;

		scalar invDen = 1.0 / sqrt(4.0 * a * c - sqr(b));
		scalar A = 2.0 * invDen;
		scalar B = ::atan((2*a*min(yPlus,yPlusSwitch)+b) * invDen);
		scalar C = ::atan((b) * invDen);
		scalar D = 1.0/.4767;

		if(yPlus < 40)
		{
			Tplus = A * (B-C);
		}
		else
		{
			Tplus = A * (B-C) + D * log(yPlus/yPlusSwitch);
		}


        scalar alphaEff =
                            rhoCell[faceI] * uTau * Tcell[faceI]
                            *
                            (
                                log
                                (
                                    Tcell[faceI]/Tw[faceI]
                                )
                                /
                                (dT[faceI] + VSMALL)
                            )
                            /(Tplus) ;


//		Info << "Tplus = " << 2.1 * log(yPlus) + 2.5 << ", Tplus new = " << Tplus << ", alphaEff = " << alphaEff << endl;

        // Update turbulent thermal diffusivity
        alphatw[faceI] = max(0.0, alphaEff - alphaw[faceI]);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void exactHanReitzWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("C1") << C1_ << token::END_STATEMENT << nl;
    os.writeKeyword("C2") << C2_ << token::END_STATEMENT << nl;
    os.writeKeyword("Cmu") << Cmu_ << token::END_STATEMENT << nl;
    os.writeKeyword("kappa") << kappa_ << token::END_STATEMENT << nl;
    os.writeKeyword("E") << E_ << token::END_STATEMENT << nl;
    os.writeKeyword("cHeat") << cHeat_ << token::END_STATEMENT << nl;
    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    exactHanReitzWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
