/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    linearGeneratorModel

Description
    base class for phenomenological soot modelling

\*---------------------------------------------------------------------------*/

#ifndef linearGeneratorModel_H
#define linearGeneratorModel_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "engineTime.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class linearGeneratorModel Declaration
\*---------------------------------------------------------------------------*/

class linearGeneratorModel
{

protected:

        
public:

    //- Runtime type information
        TypeName("linearGeneratorModel");


        declareRunTimeSelectionTable
        (
            autoPtr,
            linearGeneratorModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );

    // Constructors

        //- Construct from components
        linearGeneratorModel
        (
            const dictionary& dict
        );

    // Selector

        static autoPtr<linearGeneratorModel> New
        (
            const engineTime& engineDB
        );

    // Destructor

        virtual ~linearGeneratorModel();

    // Member Functions

        virtual scalar FGen(scalar vel, scalar time) const = 0;
	virtual scalar E1(scalar position, scalar vel) const = 0;
	virtual scalar E2(scalar position, scalar vel) const = 0;
	virtual scalar E3(scalar position, scalar vel) const = 0;
	virtual scalar C(scalar position, scalar vel, scalar time) const = 0;
	virtual scalar Power(scalar position, scalar vel, scalar time) const = 0;
        

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

