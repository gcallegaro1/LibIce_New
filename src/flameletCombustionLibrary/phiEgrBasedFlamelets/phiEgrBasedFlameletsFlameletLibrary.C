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

\*---------------------------------------------------------------------------*/

#include "phiEgrBasedFlameletsFlameletLibrary.H"
#include "addToRunTimeSelectionTable.H"

#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(phiEgrBasedFlameletsFlameletLibrary, 0);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::phiEgrBasedFlameletsFlameletLibrary::phiEgrBasedFlameletsFlameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
    alpha_
    (
        IOobject
        (
            typeName + "::alpha",
            T.timeName(),
            T,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.lookupObject<fvMesh>("region0"),
        dimensionedScalar("zero", dimless, 0.0)
    ),
    phi_
    (
        IOobject
        (
            typeName + "::phi",
            T.timeName(),
            T,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.lookupObject<fvMesh>("region0"),
        dimensionedScalar("zero", dimless, 0.0)
    ),
    Zst_
    (
        IOobject
        (
            typeName + "::Zst",
            T.timeName(),
            T,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.lookupObject<fvMesh>("region0"),
        dimensionedScalar("zero", dimless, 0.0)
    ),
    egrStar_
    (
        IOobject
        (
            typeName + "::egrStar",
            T.timeName(),
            T,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.lookupObject<fvMesh>("region0"),
        dimensionedScalar("zero", dimless, 0.0)
    ),
    egrFieldName_(dict.lookupOrDefault<word>("egrFieldName", "transpEGR"))
{
    Info << "egrFieldName: " << egrFieldName_ << endl;
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::phiEgrBasedFlameletsFlameletLibrary::~phiEgrBasedFlameletsFlameletLibrary()
{
}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::phiEgrBasedFlameletsFlameletLibrary::updateZst
(
    const volScalarField& Z
) const
{
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst" << endl;

    // lookup EGR and initialize mixture properties
    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);

    // Initialize mixture properties
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst: Initializing mixture properties" << endl;

    // Compute alpha and phi from Z and EGR
    alpha_ = max((dimensionedScalar("one", dimless, 1.0) - egr)/max(Z, SMALL) - dimensionedScalar("one", dimless, 1.0), SMALL);
    alpha_.correctBoundaryConditions();
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst: alpha_ computed" << endl;

    phi_ = (alphaSt()/alpha_);
    phi_.correctBoundaryConditions();
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst: phi_ computed" << endl;

    // Compute egrStar defined as (m_egr/(m_air + m_egr))
    egrStar_ = min(max(egr/max((dimensionedScalar("one", dimless, 1.0) - Z), SMALL), 0.0), 1.0);
    egrStar_.correctBoundaryConditions();
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst: egrStar_ computed" << endl;

    // Compute stoichiometric mixture fraction
    Zst_ = ((dimensionedScalar("one", dimless, 1.0) - egr)/(dimensionedScalar("one", dimless, 1.0) + alphaSt()));
    Zst_.correctBoundaryConditions();
    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst: Zst_ computed" << endl;

    Info << "phiEgrBasedFlameletsFlameletLibrary::updateZst END" << endl;
}


