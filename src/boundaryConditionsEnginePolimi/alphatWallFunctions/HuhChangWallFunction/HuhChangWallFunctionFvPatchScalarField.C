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

void HuhChangWallFunctionFvPatchScalarField::checkType()
{
    if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorIn
        (
            "HuhChangWallFunctionFvPatchScalarField::checkType()"
        )
            << "Patch type for patch " << patch().name() << " must be wall\n"
            << "Current patch type is " << patch().type() << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

HuhChangWallFunctionFvPatchScalarField::
HuhChangWallFunctionFvPatchScalarField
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


HuhChangWallFunctionFvPatchScalarField::
HuhChangWallFunctionFvPatchScalarField
(
    const HuhChangWallFunctionFvPatchScalarField& ptf,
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


HuhChangWallFunctionFvPatchScalarField::
HuhChangWallFunctionFvPatchScalarField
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


HuhChangWallFunctionFvPatchScalarField::
HuhChangWallFunctionFvPatchScalarField
(
    const HuhChangWallFunctionFvPatchScalarField& awfpsf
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


HuhChangWallFunctionFvPatchScalarField::
HuhChangWallFunctionFvPatchScalarField
(
    const HuhChangWallFunctionFvPatchScalarField& awfpsf,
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

void HuhChangWallFunctionFvPatchScalarField::updateCoeffs()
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
        
    volScalarField DpDt = fvc::ddt(ttm.thermo().p()); 
   
    const scalar Cmu25 = pow025(Cmu_);

    const scalarField& y = turbModel.y()[patchI];

    //const scalarField& muw = turbModel.mu()().boundaryField()[patchI];
    //const scalarField& alphaw = ttm.thermo().alpha().boundaryField()[patchI];

    const scalarField& muw = turbModel.mu(patchI);
    const scalarField& alphaw = ttm.thermo().alpha(patchI);

    scalarField& alphatw = *this;

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();

    const scalarField& rhow = turbModel.rho().boundaryField()[patchI];

    scalarField rhoCell = turbModel.rho().boundaryField()[patchI].patchInternalField();

    const fvPatchScalarField& Tw =
        ttm.thermo().T().boundaryField()[patchI];

    //scalarField cpw = ttm.thermo().Cp()().boundaryField()[patchI];    

    scalarField cpw = ttm.thermo().Cp(Tw, patchI);    

    const scalarField Tpatch =
        ttm.thermo().T().boundaryField()[patchI].patchInternalField();  

    scalarField cpCell = ttm.thermo().Cp(Tpatch, patchI);    

    //scalarField cpCell = ttm.thermo().Cp()().boundaryField()[patchI].patchInternalField();    


    const scalarField delT(Tw - Tw.patchInternalField());
    const scalarField Tcell(Tw.patchInternalField());

    const fvPatchScalarField& dpdtw =
        DpDt.boundaryField()[patchI];

    scalar dpdtAveraged = 0;
    scalar totArea = 0.0;

    forAll(dpdtw, facei)
    {
        dpdtAveraged += dpdtw[facei];
        totArea += patch().magSf()[facei];
    }
    
//    dpdtAveraged /= (totArea+SMALL);
    dpdtAveraged = DpDt.weightedAverage(DpDt.mesh().V()).value();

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
//            Info << "yPlus = " << yPlus << endl;
//            Info << "delT = " << delT[faceI] << ", uTau = " << uTau << ", cpw = " << cpw[faceI] << ", rhow = " << rhow[faceI] << endl;
            
            scalar A = rhoCell[faceI] * cpCell[faceI] * uTau * delT[faceI];
//            Info << "A = " << A << endl;
            scalar B = Pr * yPlus;
//            Info << "B = " << B << endl;

//            scalar C = 0.5 * Pr * sqr(yPlus) * dpdtw[faceI] * nu/uTau; 
            scalar C = 0.5 * Pr * sqr(yPlus) * dpdtAveraged * nu/uTau; 

            if(!includeDpDt_)
            {
                C = 0.0;
            }
            
//            Info << "C = " << C << endl;
            alphaEff = (A - C)/B * y[faceI] / (cpw[faceI] * (delT[faceI] + SMALL));
//            Info << "alphaEff = " << alphaEff << endl;
        }
        else
        {
//            Info << "yPlus = " << yPlus << endl;
//            Info << "delT = " << delT[faceI] << ", uTau = " << uTau << ", cpw = " << cpw[faceI] << ", rhow = " << rhow[faceI] << endl;
            scalar A = rhoCell[faceI] * cpCell[faceI] * uTau * delT[faceI];
//            Info << "A = " << A << endl;
            scalar B = 13.2 * Pr + 2.195 * log(yPlus) - 5.66;
//            Info << "B = " << B << endl;


//            scalar C = (87.12 * Pr + 2.195 * yPlus - 28.98) * dpdtw[faceI] * nu/uTau; 

            scalar C = (87.12 * Pr + 2.195 * yPlus - 28.98) * dpdtAveraged * nu/uTau; 

            if(!includeDpDt_)
            {
                C = 0.0;
            }

//            Info << "C = " << C << endl;
            alphaEff = (A - C)/B * y[faceI] / (cpw[faceI] * (delT[faceI] + SMALL));
//            Info << "alphaEff = " << alphaEff << endl;
        }
        alphaEff *= cHeat_;

        // Update turbulent thermal diffusivity
        alphatw[faceI] = max(0.0, alphaEff - alphaw[faceI]);

    }

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void HuhChangWallFunctionFvPatchScalarField::write(Ostream& os) const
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
    HuhChangWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// ************************************************************************* //
