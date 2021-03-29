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

#include "VDHTWallFunctionFvPatchScalarField.H"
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

const scalar VDHTWallFunctionFvPatchScalarField::a1_(1.67212e-06);
const scalar VDHTWallFunctionFvPatchScalarField::a2_(170.672);



void VDHTWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "VDHTWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

VDHTWallFunctionFvPatchScalarField::
VDHTWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    M_(1.12),
    Cmu_(0.09),
    kappa_(0.41),
    E_(9.8),
    cHeat_(1.0)
{
    checkType();
}


VDHTWallFunctionFvPatchScalarField::
VDHTWallFunctionFvPatchScalarField
(
    const VDHTWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    M_(ptf.M_),
    Cmu_(ptf.Cmu_),
    kappa_(ptf.kappa_),
    E_(ptf.E_),
    cHeat_(ptf.cHeat_)
{}


VDHTWallFunctionFvPatchScalarField::
VDHTWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    M_(dict.lookupOrDefault<scalar>("M", 1.12)),
    Cmu_(dict.lookupOrDefault<scalar>("Cmu", 0.09)),
    kappa_(dict.lookupOrDefault<scalar>("kappa", 0.41)),
    E_(dict.lookupOrDefault<scalar>("E", 9.8)),
    cHeat_(dict.lookupOrDefault<scalar>("cHeat", 1.0))
{
    checkType();
}


VDHTWallFunctionFvPatchScalarField::
VDHTWallFunctionFvPatchScalarField
(
    const VDHTWallFunctionFvPatchScalarField& awfpsf
)
:
    fixedValueFvPatchScalarField(awfpsf),
    M_(awfpsf.M_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_)
{
    checkType();
}


VDHTWallFunctionFvPatchScalarField::
VDHTWallFunctionFvPatchScalarField
(
    const VDHTWallFunctionFvPatchScalarField& awfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(awfpsf, iF),
    M_(awfpsf.M_),
    Cmu_(awfpsf.Cmu_),
    kappa_(awfpsf.kappa_),
    E_(awfpsf.E_),
    cHeat_(awfpsf.cHeat_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void VDHTWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    Info << "Name, B.C. = " << patch().name() << endl;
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

    const scalarField& mutw = turbModel.mut()().boundaryField()[patchI];

    const scalarField& alphaw = turbModel.transport().alpha().boundaryField()[patchI];
    scalarField alphaCell = turbModel.transport().alpha().boundaryField()[patchI].patchInternalField();

    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();

    const scalarField& rhow = turbModel.rho().boundaryField()[patchI];

    scalarField rhoCell = turbModel.rho().boundaryField()[patchI].patchInternalField();

//    const fvPatchScalarField& hw =
//        turbModel.thermo().h().boundaryField()[patchI];

    const fvPatchScalarField& Tw =
        turbModel.transport().T().boundaryField()[patchI];

    const scalarField delT(Tw.patchInternalField() - Tw);
    const scalarField Tcell(Tw.patchInternalField());

    scalarField cpw = turbModel.transport().Cp()().boundaryField()[patchI];
    scalarField cpCell = turbModel.transport().Cp()().boundaryField()[patchI].patchInternalField();
    scalarField cvCell = turbModel.transport().Cv()().boundaryField()[patchI].patchInternalField();

    scalarField CpByCv = cpCell/cvCell;

    scalarField dh(delT.size(), 0.0);
    scalarField dT(delT.size(), 0.0);
    scalarField alphaTot(delT.size(), 0.0);

    if(db().foundObject<volScalarField>("hs"))
    {
        const volScalarField& hs = db().lookupObject<volScalarField>("hs");

        const fvPatchScalarField& hw = hs.boundaryField()[patchI];
        dh = hw.snGrad();
        dT = Tw.snGrad();

    }
    else
    {
        const volScalarField& h = db().lookupObject<volScalarField>("h");
        const fvPatchScalarField& hw = h.boundaryField()[patchI];
        dh = hw.snGrad();
        dT = Tw.snGrad();
    }

    Info << "ustar" << endl;
    scalarField uStar =  Cmu25*sqrt(k.boundaryField()[patchI].patchInternalField());
    Info << "yPlus" << endl;
    Info << "muCell = " << muCell;
    Info << "rhoCell = " << rhoCell;
    scalarField yPlus = uStar * y/(muCell/rhoCell);
    Info << "Pr" << endl;
    scalarField Pr = muCell/alphaCell;
    Info << "nuw" << endl;
    scalarField nuw = muw/rhow;
    Info << "Tgas" << endl;
    scalarField Tgas = turbModel.transport().T().boundaryField()[patchI].patchInternalField();
    Info << "qw" << endl;
    
    scalarField qw =    (
                            a1_*uStar*cpw/nuw
                        )
                        *
                        (
                            tFunction(Tgas) - tFunction(scalarField(Tgas.size(), Tw[0]))
                        )
                        /
                        Gamma
                        (
                            Tgas,
                            Tw[0],
                            yPlus
                        );


    Info << "alphatw" << endl;

    forAll(alphatw, faceI)
    {
        
        scalar alphaEff = qw[faceI]/(-dh[faceI] + VSMALL);
    
        alphatw[faceI] = max(( alphaEff - alphaw[faceI]), 0.0);

    }


    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void VDHTWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("M") << M_ << token::END_STATEMENT << nl;
    os.writeKeyword("Cmu") << Cmu_ << token::END_STATEMENT << nl;
    os.writeKeyword("kappa") << kappa_ << token::END_STATEMENT << nl;
    os.writeKeyword("E") << E_ << token::END_STATEMENT << nl;
    os.writeKeyword("cHeat") << cHeat_ << token::END_STATEMENT << nl;
    os.writeKeyword("maxYPlus") << maxYPlus_ << token::END_STATEMENT << nl;
    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    VDHTWallFunctionFvPatchScalarField
);


const scalarField VDHTWallFunctionFvPatchScalarField::Gamma
(
    const scalarField& Tc,
    const scalar& Tw,
    const scalarField& yPlus
) const
{

    scalarField gamma(Tc.size(), 0.0);

    forAll(gamma, facei)
    {

        const scalar& Tci = Tc[facei];
        const scalar& yPlusi = yPlus[facei];

        if(yPlus[facei] < 45)
        {
            gamma[facei] =
                            pow
                            (
                                Tci/Tw,
                                M_
                            )
                            *
                            (
                                7.12196 * atan(0.0925855 * yPlusi + 0.0890245)
                                -
                                0.632362
                            );
        }
        else
        {
            gamma[facei] =
                            pow
                            (
                                Tci/Tw,
                                M_
                            )
                            *
                            (
                                1.69492 * log(yPlusi) + 2.4589
                            );
        }
    }

    return gamma;

}

const scalarField VDHTWallFunctionFvPatchScalarField::tFunction
(
    const scalarField& T
) const
{
    scalarField func = 2.0 * atan(sqrt(T)/sqrt(a2_)) * pow(a2_, 1.5) - 2.0 * sqrt(T) * a2_ + (2.0/3.0) * pow(T, 1.5);
    return func;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
