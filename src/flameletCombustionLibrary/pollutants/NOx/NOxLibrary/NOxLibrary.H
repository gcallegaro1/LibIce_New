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
    Foam::NOxLibrary

Description

SourceFiles
    NOxLibrary.C

\*---------------------------------------------------------------------------*/

#ifndef NOxLibrary_H
#define NOxLibrary_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "flameletCombustionLibrary.H"
#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class NOxLibrary Declaration
\*---------------------------------------------------------------------------*/

class NOxLibrary
{

protected:

        dictionary dict_;
        const Time& Time_;

        const autoPtr<flameletCombustionLibrary>& fLibrary_;

private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        NOxLibrary(const NOxLibrary&);

        //- Disallow default bitwise assignment
        void operator=(const NOxLibrary&);

public:

        //- Runtime type information
        TypeName("NOxLibrary");

    // Static data members

        declareRunTimeSelectionTable
        (
            autoPtr,
            NOxLibrary,
            dictionary,
            (
                dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
            ),
            (dict, T, fLibrary)
        );

    // Constructors

        //- Construct from components
        NOxLibrary
        (
            dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
        );

    // Selectors

        //- Select null constructed
        static autoPtr<NOxLibrary> New
        (
            dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
        );

    //- Destructor
    virtual ~NOxLibrary();

    virtual volScalarField NOxSourceFromC
    (
        const scalar& deltaT,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& C,
        const volScalarField& C2,
        const volScalarField& ChiSt,
        const volScalarField& Tu,
        const volScalarField& p,
        const volScalarField& rho,
        const volScalarField& normalizedNOx, 
        const PtrList<volScalarField>& Y,
        const volScalarField& h,
        volScalarField& Sh
    ) const = 0;

    virtual volScalarField NOxSourceFromNOx
    (
        const scalar& deltaT,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& C,
        const volScalarField& C2,
        const volScalarField& ChiSt,
        const volScalarField& Tu,
        const volScalarField& p,
        const volScalarField& rho,
        const PtrList<volScalarField>& Y,
        const volScalarField& h,
        volScalarField& Sh
    ) const = 0;

    virtual volScalarField NOxMax
    (
        const scalar& deltaT,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& C,
        const volScalarField& C2,
        const volScalarField& ChiSt,
        const volScalarField& Tu,
        const volScalarField& p,
        volScalarField& Sh
    ) const = 0;

    virtual scalar ZMinForNOx() const
    {
        return 0;
    }

    virtual scalar ZMaxForNOx() const
    {
        return 1.0;
    }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
