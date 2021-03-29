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

#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "multiComponentMixture.H"
#include "psiReactionThermo.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::gradientTotalEnthalpyFvPatchScalarField::gradientTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(p, iF)
{}


Foam::gradientTotalEnthalpyFvPatchScalarField::gradientTotalEnthalpyFvPatchScalarField
(
    const gradientTotalEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedGradientFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::gradientTotalEnthalpyFvPatchScalarField::gradientTotalEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFvPatchScalarField(p, iF, dict)
{}


Foam::gradientTotalEnthalpyFvPatchScalarField::gradientTotalEnthalpyFvPatchScalarField
(
    const gradientTotalEnthalpyFvPatchScalarField& tppsf
)
:
    fixedGradientFvPatchScalarField(tppsf)
{}


Foam::gradientTotalEnthalpyFvPatchScalarField::gradientTotalEnthalpyFvPatchScalarField
(
    const gradientTotalEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedGradientFvPatchScalarField(tppsf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::gradientTotalEnthalpyFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    const label patchi = patch().index();

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(thermo.T().boundaryField()[patchi]);

    const volScalarField& T = thermo.T();
    const volScalarField& p = thermo.p();
    
    Tw.evaluate();

    const scalarField& pw = thermo.p().boundaryField()[patchi];
    
    //scalarField hw = bthermo.he(pw, Tw, patchi);
    //scalarField hwCells = bthermo.he(pw, Tw, patch().faceCells());

    scalarField hw = bthermo.he(Tw, patchi);
    scalarField hwCells = bthermo.he(Tw, patch().faceCells());

    const PtrList<volScalarField>& Y = thermo.composition().Y();

    PtrList<gasHThermoPhysics> gasProperties(Y.size());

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

    forAll(hwCells, facei)
    {
        label celli = patch().faceCells()[facei];
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Y, ns)
        {
            mixture += Y[ns][celli]/gasProperties[ns].W() * gasProperties[ns];
        }
        scalar Ti = T[celli];
        scalar pi = p[celli];
        hwCells[facei] = mixture.Hs(pi, Ti) + mixture.Hf();
    }

    forAll(hw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(Y, ns)
        {
            mixture += Y[ns].boundaryField()[patchi][facei]/gasProperties[ns].W() * gasProperties[ns];
        }
        hw[facei] = mixture.Hs(pw[facei], Tw[facei]) + mixture.Hf();
    }

    gradient() = thermo.Cp(Tw, patchi)*Tw.snGrad()
    + patch().deltaCoeffs()*
    (
        hw
      - hwCells
    );

    fixedGradientFvPatchScalarField::updateCoeffs();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        gradientTotalEnthalpyFvPatchScalarField
    );
}


// ************************************************************************* //
