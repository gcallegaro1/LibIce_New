/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "temperature1DFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

temperature1DFvPatchScalarField::temperature1DFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    name1DField_("Undefined")
{}


temperature1DFvPatchScalarField::temperature1DFvPatchScalarField
(
    const temperature1DFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    name1DField_(ptf.name1DField_)
{}


temperature1DFvPatchScalarField::temperature1DFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF),
    name1DField_(dict.lookup("Tname"))
{
    if (dict.found("value"))
    {
        fvPatchField<scalar>::operator=
        (
            scalarField("value", dict, p.size())
        );
    }
    else
    {
        updateCoeffs();
    }
}


temperature1DFvPatchScalarField::temperature1DFvPatchScalarField
(
    const temperature1DFvPatchScalarField& tppsf
)
:
    fixedValueFvPatchScalarField(tppsf),
    name1DField_(tppsf.name1DField_)
{}


temperature1DFvPatchScalarField::temperature1DFvPatchScalarField
(
    const temperature1DFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(tppsf, iF),
    name1DField_(tppsf.name1DField_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void temperature1DFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const fvPatchScalarField& T_1d =
        patch().lookupPatchField<volScalarField, scalar>(name1DField_);

    operator==(T_1d);

    fixedValueFvPatchScalarField::updateCoeffs();
}


void temperature1DFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
//    writeEntry("value", os);
    writeEntry(os, "value", *this);
    os.writeKeyword("Tname") << name1DField_ << token::END_STATEMENT << nl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField(fvPatchScalarField, temperature1DFvPatchScalarField);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
