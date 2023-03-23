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

#include "uniformFixedValueAndGradientFvPatchField.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::uniformFixedValueAndGradientFvPatchField<Type>::uniformFixedValueAndGradientFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    mixedFvPatchField<Type>(p, iF),
    uniformValue_(),
    uniformGrad_(),
    uniformValueWeight_(0.0)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}


template<class Type>
Foam::uniformFixedValueAndGradientFvPatchField<Type>::uniformFixedValueAndGradientFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchField<Type>(p, iF),
    uniformValue_(Function1<Type>::New("uniformValue", dict)),
    uniformGrad_(Function1<Type>::New("uniformGrad", dict)),
    uniformValueWeight_(dict.lookupOrDefault<scalar>("uniformValueWeight", 0.5))
{   
    this->evaluate();
}


template<class Type>
Foam::uniformFixedValueAndGradientFvPatchField<Type>::uniformFixedValueAndGradientFvPatchField
(
    const uniformFixedValueAndGradientFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchField<Type>(ptf, p, iF, mapper, false), // Don't map
    uniformValue_(ptf.uniformValue_, false),
    uniformGrad_(ptf.uniformGrad_, false),
    uniformValueWeight_(ptf.uniformValueWeight_)
{
    this->evaluate(); //Maybe redundant?
}


template<class Type>
Foam::uniformFixedValueAndGradientFvPatchField<Type>::uniformFixedValueAndGradientFvPatchField
(
    const uniformFixedValueAndGradientFvPatchField<Type>& ptf
)
:
    mixedFvPatchField<Type>(ptf),
    uniformValue_(ptf.uniformValue_, false),
    uniformGrad_(ptf.uniformGrad_, false),
    uniformValueWeight_(ptf.uniformValueWeight_)
{}


template<class Type>
Foam::uniformFixedValueAndGradientFvPatchField<Type>::uniformFixedValueAndGradientFvPatchField
(
    const uniformFixedValueAndGradientFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    mixedFvPatchField<Type>(ptf, iF),
    uniformValue_(ptf.uniformValue_, false),
    uniformGrad_(ptf.uniformGrad_, false),
    uniformValueWeight_(ptf.uniformValueWeight_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::uniformFixedValueAndGradientFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }
    
    const scalar t = this->db().time().timeOutputValue();
    this->refValue() = uniformValue_->value(t);
    this->refGrad() = uniformGrad_->value(t);
    this->valueFraction() = uniformValueWeight_;

    fvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::uniformFixedValueAndGradientFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);
    writeEntry(os, uniformValue_());
    writeEntry(os, uniformGrad_());
    writeEntry(os, "uniformValueWeight", uniformValueWeight_);
    writeEntry(os, "value", *this);
}

// ************************************************************************* //
