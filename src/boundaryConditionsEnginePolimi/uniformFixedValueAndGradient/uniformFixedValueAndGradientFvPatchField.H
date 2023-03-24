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

Class
    Foam::uniformFixedValueAndGradientFvPatchField

Description
    This boundary condition provides a mixed boundary condition between
    a uniform fixed value and a uniform fixed gradient.
    
    The respective contributions from each is determined by a weight field:

        \f[
            x_p = w x_p + (1-w) \left(x_c + \frac{\nabla_\perp x}{\Delta}\right)
        \f]

    where
    \vartable
        x_p   | patch values
        x_c   | patch internal cell values
        w     | weight field
        \Delta| inverse distance from face centre to internal cell centre
        w     | weighting (0-1) - uniformValueWeight
    \endvartable

Usage
    \table
        Property            | Description                                        | Required    | Default value
        uniformValueWeight  | weight field                                       | no          | 0.5
        uniformValue        | fixed value                                        | yes         |
        uniformGrad         | patch normal gradient (towards outside the domain) | yes         |
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type                uniformFixedValueAndGradient;
        uniformValue        constant 0.2;
        uniformGrad         constant 0.1;
        uniformValueWeight  0.5;
    }
    \endverbatim

Note
    Both uniformValue and uniformGrad entries are a Function1 type, able 
    to describe time varying functions.  The example above gives the usage 
    for supplying a constant value.

See also
    Foam::Function1s
    Foam::mixedFvPatchField

SourceFiles
    uniformFixedValueAndGradientFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef uniformFixedValueAndGradientFvPatchField_H
#define uniformFixedValueAndGradientFvPatchField_H

#include "mixedFvPatchField.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class uniformFixedValueAndGradientFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class uniformFixedValueAndGradientFvPatchField
:
    public mixedFvPatchField<Type>
{
    // Private Data

        //- Uniform value
        autoPtr<Function1<Type>> uniformValue_;
        
        //- Uniform patch-normal gradient
        autoPtr<Function1<Type>> uniformGrad_;
        
        //- Fraction (0-1) of value used for boundary condition
        scalar uniformValueWeight_;


public:

    //- Runtime type information
    TypeName("uniformFixedValueAndGradient");


    // Constructors

        //- Construct from patch and internal field
        uniformFixedValueAndGradientFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        uniformFixedValueAndGradientFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given uniformFixedValueAndGradientFvPatchField
        //  onto a new patch
        uniformFixedValueAndGradientFvPatchField
        (
            const uniformFixedValueAndGradientFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy constructor
        uniformFixedValueAndGradientFvPatchField
        (
            const uniformFixedValueAndGradientFvPatchField<Type>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchField<Type>> clone() const
        {
            return tmp<fvPatchField<Type>>
            (
                new uniformFixedValueAndGradientFvPatchField<Type>(*this)
            );
        }

        //- Copy constructor setting internal field reference
        uniformFixedValueAndGradientFvPatchField
        (
            const uniformFixedValueAndGradientFvPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<Type>>
            (
                new uniformFixedValueAndGradientFvPatchField<Type>(*this, iF)
            );
        }


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "uniformFixedValueAndGradientFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
