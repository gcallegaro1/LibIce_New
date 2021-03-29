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
    Foam::scalarDissipationRateModels::Peters

Description
    Scalar dissipation rate obtained from Peters' correlation.

SourceFiles
    Peters.C

\*---------------------------------------------------------------------------*/

#ifndef multiSpeciesProgressVariable_H
#define multiSpeciesProgressVariable_H

#include "progressVariable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class multiSpeciesProgressVariable
:
    public progressVariable
{
    // Private Data

        dictionary coeffsDict_;
        
        wordList speciesNames_;
        scalarField coefficients_;

        //- Construct as copy (not implemented)
        multiSpeciesProgressVariable(const multiSpeciesProgressVariable&);

        void operator=(const multiSpeciesProgressVariable&);

        void checkIndexes(); 

public:

    //- Runtime type information
    TypeName("multiSpecies");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        multiSpeciesProgressVariable
        (
            const PtrList<volScalarField>& Y,
            const PtrList<gasHThermoPhysics>& speciesData,
            const volScalarField& T,
            dictionary dict
        );


    //- Destructor
    virtual ~multiSpeciesProgressVariable();


};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
