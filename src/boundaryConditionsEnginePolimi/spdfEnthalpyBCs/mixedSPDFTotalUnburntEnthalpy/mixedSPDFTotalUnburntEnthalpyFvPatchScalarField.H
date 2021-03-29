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
    Foam::mixedSPDFTotalUnburntEnthalpyFvPatchScalarField

Description
    Mixed boundary conditions for enthalpy

SourceFiles
    mixedSPDFTotalUnburntEnthalpyFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef mixedSPDFTotalUnburntEnthalpyFvPatchScalarField_H
#define mixedSPDFTotalUnburntEnthalpyFvPatchScalarField_H

#include "mixedFvPatchFields.H"

#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class mixedSPDFTotalUnburntEnthalpyFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
:
    public mixedFvPatchScalarField
{

    // private members data

    word CpName_;
    word TName_;
    wordList YNames_;

    void setFieldNames();

public:

    //- Runtime type information
    TypeName("mixedSPDFTotalUnburntEnthalpy");


    // Constructors

        //- Construct from patch and internal field
        mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        // onto a new patch
        mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedSPDFTotalUnburntEnthalpyFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedSPDFTotalUnburntEnthalpyFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new mixedSPDFTotalUnburntEnthalpyFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        mixedSPDFTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedSPDFTotalUnburntEnthalpyFvPatchScalarField&,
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
                new mixedSPDFTotalUnburntEnthalpyFvPatchScalarField(*this, iF)
            );
        }


    // Member functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
