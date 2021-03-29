/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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
    Foam::progressVariable

Description

SourceFiles
    progressVariable.C

\*---------------------------------------------------------------------------*/

#ifndef progressVariable_H
#define progressVariable_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class progressVariable Declaration
\*---------------------------------------------------------------------------*/

class progressVariable
{

protected:

        // index of species in progress variable
        labelList indexes_;

        // coefficients for each species
        scalarField coeffs_;

        // composition
        const PtrList<volScalarField>& Y_;

        // temperature
        const volScalarField& T_;

        // species data
        const PtrList<gasHThermoPhysics>& speciesData_;

        // species data
        dictionary dict_;

private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        progressVariable(const progressVariable&);

        //- Disallow default bitwise assignment
        void operator=(const progressVariable&);

public:

        //- Runtime type information
        TypeName("progressVariable");

    // Static data members

        declareRunTimeSelectionTable
        (
            autoPtr,
            progressVariable,
            dictionary,
            (
                const PtrList<volScalarField>& Y,
                const PtrList<gasHThermoPhysics>& speciesData,
                const volScalarField& T,
                dictionary dict
            ),
            (Y, speciesData, T, dict)
        );

    // Constructors

        //- Construct from components
        progressVariable
        (
            const PtrList<volScalarField>& Y,
            const PtrList<gasHThermoPhysics>& speciesData,
            const volScalarField& T,
            dictionary dict
        );

    // Selectors

        //- Select null constructed
        static autoPtr<progressVariable> New
        (
            const PtrList<volScalarField>& Y,
            const PtrList<gasHThermoPhysics>& speciesData,
            const volScalarField& T,
            dictionary dict
        );


    //- Destructor
    virtual ~progressVariable();


    // Member Functions

        inline labelList& indexes()
        {
            return indexes_;
        }

        inline const labelList& indexes() const
        {
            return indexes_;
        }

        inline scalarField& coeffs()
        {
            return coeffs_;
        }

        inline const scalarField& coeffs() const
        {
            return coeffs_;
        }


        virtual scalar compute(label celli) const;

        void normalize(scalarField& c) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
