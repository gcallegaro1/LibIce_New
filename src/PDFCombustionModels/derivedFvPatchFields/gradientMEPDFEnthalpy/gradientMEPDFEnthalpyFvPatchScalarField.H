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
    Foam::gradientMEPDFEnthalpyFvPatchScalarField

Description
    This boundary condition provides a gradient condition for energy. This is
    selected when the corresponding temperature condition is zeroGradient,
    fixedGradient or gradientMEPDFEnthalpyCalculatedTemperature.

    If the temperature condition is fixedGradient or zeroGradient, the
    parameters of the energy condition are obtained from a linearisation of the
    corresponding parameters of the temperature condition.

    If the temperature condition is gradientMEPDFEnthalpyCalculatedTemperature, then
    the temperature condition explicitly provides an energy gradient field, so
    no linearisation is needed.

See also
    Foam::zeroGradientFvPatchScalarField
    Foam::fixedGradientFvPatchScalarField
    Foam::gradientMEPDFEnthalpyCalculatedTemperatureFvPatchScalarField

SourceFiles
    gradientMEPDFEnthalpyFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef gradientMEPDFEnthalpyFvPatchScalarField_H
#define gradientMEPDFEnthalpyFvPatchScalarField_H

#include "fixedGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class gradientMEPDFEnthalpyFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class gradientMEPDFEnthalpyFvPatchScalarField
:
    public fixedGradientFvPatchScalarField
{


private:

    // private members data

    word CpName_;
    word TName_;
    wordList YNames_;
    bool isMoment_;
    word momentName_;
    word pMomName_;

    void setFieldNames();

public:

    //- Runtime type information
    TypeName("gradientMEPDFEnthalpy");


    // Constructors

        //- Construct from patch and internal field
        gradientMEPDFEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        gradientMEPDFEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given gradientMEPDFEnthalpyFvPatchScalarField
        // onto a new patch
        gradientMEPDFEnthalpyFvPatchScalarField
        (
            const gradientMEPDFEnthalpyFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy constructor
        gradientMEPDFEnthalpyFvPatchScalarField
        (
            const gradientMEPDFEnthalpyFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new gradientMEPDFEnthalpyFvPatchScalarField(*this)
            );
        }

        //- Copy constructor setting internal field reference
        gradientMEPDFEnthalpyFvPatchScalarField
        (
            const gradientMEPDFEnthalpyFvPatchScalarField&,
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
                new gradientMEPDFEnthalpyFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
