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

#ifndef noNOxLibrary_H
#define noNOxLibrary_H

#include "flameletCombustionLibrary.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "IFstream.H"
#include "NOxLibrary.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class noNOxLibrary
:
    public NOxLibrary
{

private:

        //- Construct as copy (not implemented)
        noNOxLibrary(const noNOxLibrary&);

        void operator=(const noNOxLibrary&);


public:

    //- Runtime type information
    TypeName("off");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        noNOxLibrary
        (
            dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
        );


    //- Destructor
    virtual ~noNOxLibrary();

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
    ) const;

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
    ) const;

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
    ) const;

    

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
