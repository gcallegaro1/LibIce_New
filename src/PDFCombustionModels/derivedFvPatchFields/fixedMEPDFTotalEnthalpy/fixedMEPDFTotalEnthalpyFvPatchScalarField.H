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
    Foam::fixedMEPDFTotalEnthalpyFvPatchScalarField

Description
    This boundary condition provides a fixed condition for energy. This is
    selected when the corresponding temperature condition is fixedValue.

See also
    Foam::fixedValueFvPatchField

SourceFiles
    fixedMEPDFTotalEnthalpyFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef fixedMEPDFTotalEnthalpyFvPatchScalarField_H
#define fixedMEPDFTotalEnthalpyFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class fixedMEPDFTotalEnthalpyFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class fixedMEPDFTotalEnthalpyFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{

private:


    word CpName_;
    word TName_;
    wordList YNames_;
    bool isMoment_;
    word momentName_;

    void setFieldNames();



public:

    //- Runtime type information
    TypeName("fixedMEPDFTotalEnthalpy");


    // Constructors

        //- Construct from patch and internal field
        fixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        fixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given fixedMEPDFTotalEnthalpyFvPatchScalarField
        // onto a new patch
        fixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fixedMEPDFTotalEnthalpyFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy constructor
        fixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fixedMEPDFTotalEnthalpyFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new fixedMEPDFTotalEnthalpyFvPatchScalarField(*this)
            );
        }

        //- Copy constructor setting internal field reference
        fixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fixedMEPDFTotalEnthalpyFvPatchScalarField&,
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
                new fixedMEPDFTotalEnthalpyFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#endif

// ************************************************************************* //
