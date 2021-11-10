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

\*---------------------------------------------------------------------------*/

#include "gasoline.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(gasoline, 0);
    addToRunTimeSelectionTable(liquidProperties, gasoline,);
    addToRunTimeSelectionTable(liquidProperties, gasoline, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::gasoline::gasoline()
:
    liquidProperties(113.228, 548.00, 3.12419e+6, 0.411, 0.265, 171.80, 4.05773e-2, 376.30, 0.0, 0.2941, 1.5669e+4),
    rho_(2.28913904e+02,   4.65623007e-01,   5.48000000e+02,   8.35924006e-01),
    pv_(1.59849942e+01, -3.12885343e+03, 8.43655862e-01, 1.00247704e-01, 2.53221969e-02),
    hl_( 5.48000000e+02, 3.56252152e+04, -1.30720711e+01, 3.14869390e+01,  -2.86664995e+01, 1.01856658e+01),
    Cp_(-2.92479714e+03, 4.99278199e+01, -2.47200340e-01,   6.56559352e-04,  -8.52458474e-07,   4.31627349e-10),
    h_(-2.32986278e+05,   5.12636532e+03, -2.91450786e+01, 9.71068848e-02, -1.43537643e-04,8.15762914e-08),
    Cpg_( 891.838931226 , 3569.13887043 , 994.068449277 , 1381.88975615 , 432.873533275 ),
    B_(0.00239777293379205, -2.81394717721109, -585042.589139551, -1.11265768486663e+18, 1.40968738783693e+20),
    mu_(-5.37324213e+00, 8.89159954e+02, -9.11630806e-01, 2.82703617e-27,  -4.02476264e+01),
    mug_(7.77735e-08, 8.30817e-01, 4.83952e+01, 0.0),
    kappa_(-2.29811177e-01, 5.59737319e-03, -3.24534778e-05, 8.86518730e-08,  -1.18009038e-10,   6.11901399e-14),
    kappag_(-6.98476e-03, 1.20363e+00, -3.00945e+02, -2.40050e+05),
    sigma_( 5.48000000e+02, 2.14854097e-02, -3.25824704e+00, 9.59776670e+00, -7.00160394e+00, 1.59928947e+00),
    D_(147.18, 20.1, 113.228, 28.0)
{}


Foam::gasoline::gasoline
(
    const liquidProperties& l,
    const thermophysicalFunctions::NSRDS5& density,
    const thermophysicalFunctions::NSRDS1& vapourPressure,
    const thermophysicalFunctions::NSRDS6& heatOfVapourisation,
    const thermophysicalFunctions::NSRDS0& heatCapacity,
    const thermophysicalFunctions::NSRDS0& enthalpy,
    const thermophysicalFunctions::NSRDS7& idealGasHeatCapacity,
    const thermophysicalFunctions::NSRDS4& secondVirialCoeff,
    const thermophysicalFunctions::NSRDS1& dynamicViscosity,
    const thermophysicalFunctions::NSRDS2& vapourDynamicViscosity,
    const thermophysicalFunctions::NSRDS0& thermalConductivity,
    const thermophysicalFunctions::NSRDS2& vapourThermalConductivity,
    const thermophysicalFunctions::NSRDS6& surfaceTension,
    const thermophysicalFunctions::APIdiffCoef& vapourDiffusivity
)
:
    liquidProperties(l),
    rho_(density),
    pv_(vapourPressure),
    hl_(heatOfVapourisation),
    Cp_(heatCapacity),
    h_(enthalpy),
    Cpg_(idealGasHeatCapacity),
    B_(secondVirialCoeff),
    mu_(dynamicViscosity),
    mug_(vapourDynamicViscosity),
    kappa_(thermalConductivity),
    kappag_(vapourThermalConductivity),
    sigma_(surfaceTension),
    D_(vapourDiffusivity)
{}


Foam::gasoline::gasoline(const dictionary& dict)
:
    gasoline()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::gasoline::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
