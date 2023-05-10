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
    Foam::mixedMEPDFTotalEnthalpyFvPatchScalarField

Description
    This boundary condition provides a mixed condition for energy. This is
    selected when the corresponding temperature condition is mixed, or
    mixedMEPDFTotalEnthalpyCalculatedTemperature.

    If the temperature condition is mixed, the parameters of the energy
    condition are obtained from a linearisation of the corresponding parameters
    of the temperature condition.

    If the temperature condition is mixedMEPDFTotalEnthalpyCalculatedTemperature, then the
    temperature condition explicitly provides energy
    refValue/refGrad/valueFraction fields, so no linearisation is needed.

See also
    Foam::mixedFvPatchField
    Foam::mixedMEPDFTotalEnthalpyCalculatedTemperatureFvPatchField

SourceFiles
    mixedMEPDFTotalEnthalpyFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef mixedMEPDFTotalEnthalpyFvPatchScalarField_H
#define mixedMEPDFTotalEnthalpyFvPatchScalarField_H

#include "mixedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class mixedMEPDFTotalEnthalpyFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class mixedMEPDFTotalEnthalpyFvPatchScalarField
:
    public mixedFvPatchScalarField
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
    TypeName("mixedMEPDFTotalEnthalpy");


    // Constructors

        //- Construct from patch and internal field
        mixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        mixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given mixedMEPDFTotalEnthalpyFvPatchScalarField
        // onto a new patch
        mixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const mixedMEPDFTotalEnthalpyFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy constructor
        mixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const mixedMEPDFTotalEnthalpyFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new mixedMEPDFTotalEnthalpyFvPatchScalarField(*this)
            );
        }

        //- Copy constructor setting internal field reference
        mixedMEPDFTotalEnthalpyFvPatchScalarField
        (
            const mixedMEPDFTotalEnthalpyFvPatchScalarField&,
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
                new mixedMEPDFTotalEnthalpyFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Access

            //- Allow manipulation of the boundary values
            virtual bool fixesValue() const
            {
                return false;
            }


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
