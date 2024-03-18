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
    Foam::mixedTotalUnburntEnthalpyFvPatchScalarField

Description
    Mixed boundary conditions for enthalpy

SourceFiles
    mixedTotalUnburntEnthalpyFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef mixedTotalUnburntEnthalpyFvPatchScalarField_H
#define mixedTotalUnburntEnthalpyFvPatchScalarField_H

#include "mixedFvPatchFields.H"

#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class mixedTotalUnburntEnthalpyFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class mixedTotalUnburntEnthalpyFvPatchScalarField
:
    public mixedFvPatchScalarField
{

private:

    PtrList<gasHThermoPhysics> gasProperties_;

public:

    //- Runtime type information
    TypeName("mixedTotalUnburntEnthalpy");


    // Constructors

        //- Construct from patch and internal field
        mixedTotalUnburntEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        mixedTotalUnburntEnthalpyFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given mixedTotalUnburntEnthalpyFvPatchScalarField
        // onto a new patch
        mixedTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedTotalUnburntEnthalpyFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        mixedTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedTotalUnburntEnthalpyFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new mixedTotalUnburntEnthalpyFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        mixedTotalUnburntEnthalpyFvPatchScalarField
        (
            const mixedTotalUnburntEnthalpyFvPatchScalarField&,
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
                new mixedTotalUnburntEnthalpyFvPatchScalarField(*this, iF)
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
