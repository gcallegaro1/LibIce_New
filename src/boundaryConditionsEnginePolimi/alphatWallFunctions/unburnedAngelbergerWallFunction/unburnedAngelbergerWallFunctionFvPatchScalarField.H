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

Class
    unburnedAngelbergerWallFunctionFvPatchScalarField

Description
    Thermal wall function for turbulent thermal diffusivity based on the
    Jayatilleke thermal wall function

SourceFiles


\*---------------------------------------------------------------------------*/

#ifndef unburnedAngelbergerWallFunctionFvPatchScalarField_H
#define unburnedAngelbergerWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{


/*---------------------------------------------------------------------------*\
     Class unburnedAngelbergerWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class unburnedAngelbergerWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    // Private data


        scalar C1_;
        scalar C2_;
        scalar yPlusSwitch_;

        //- Cmu coefficient
        scalar Cmu_;

        //- Von Karman constant
        scalar kappa_;

        //- E coefficient
        scalar E_;

        scalar cHeat_;

        scalar maxYPlus_;

        //- Check the type of the patch
        void checkType();


public:

    //- Runtime type information
    TypeName("unburnedAngelbergerWallFunction");


    // Constructors

        //- Construct from patch and internal field
        unburnedAngelbergerWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        unburnedAngelbergerWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given an
        //  unburnedAngelbergerWallFunctionFvPatchScalarField
        //  onto a new patch
        unburnedAngelbergerWallFunctionFvPatchScalarField
        (
            const unburnedAngelbergerWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        unburnedAngelbergerWallFunctionFvPatchScalarField
        (
            const unburnedAngelbergerWallFunctionFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new unburnedAngelbergerWallFunctionFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        unburnedAngelbergerWallFunctionFvPatchScalarField
        (
            const unburnedAngelbergerWallFunctionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new unburnedAngelbergerWallFunctionFvPatchScalarField
                (
                    *this,
                    iF
                )
            );
        }


    // Member functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        // I-O

            //- Write
            void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


} // End namespace compressible
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
