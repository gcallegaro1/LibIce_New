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

#include "MDOR5e.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(MDOR5e, 0);
    addToRunTimeSelectionTable(liquidProperties, MDOR5e,);
    addToRunTimeSelectionTable(liquidProperties, MDOR5e, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MDOR5e::MDOR5e()
:
    liquidProperties
    (
        166.642,
        679.5,
        1.4186e+6,
        0.93,
        0.22,
        291.32,
        8.7467e-2,
        560.01,
        0.0,
        0.7471,
        1.6052e+4
    ),
    rho_(2.76860093e+02, 5.12252815e-01, 6.79500000e+02, 8.20647531e-01),
    pv_(2.79402034e+01, -5.91117017e+03, -7.39670033e-01, -1.79826987e-02, -1.06670439e+01),
    hl_(6.79500000e+02, 4.73723784e+05, 1.29720342e+00, -2.33347617e+00, 2.39123708e+00, -9.85612534e-01),
    Cp_
    (
        1.26822106e+03, -6.08205531e+00, 5.80996582e-02, -1.36163237e-04, 1.14570725e-07, 0
    ),
    h_
    (
        -7.14170163e+05, 1.08207920e+03, -2.57470805e+00, 1.99425968e-02, -3.68414881e-05, 2.48076902e-08
    ),
    Cpg_(1128.74592618108, 3600.8584828171, -1429.7, 2259.69988429913, 679.0),
    B_
    (
        0.0025091191718997,
       -2.46668079807106,
       -1704070.72767901,
       -3.00623548219001e+19,
        7.07320950690231e+21
    ),
    mu_(-2.71519263e+01, 2.39253440e+03, 2.24522043e+00, 2.59826871e-27, 2.82882539e+00),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(0.2047, -0.0002326, 0.0, 0.0, 0.0, 0.0),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(6.93221229e+02, 5.04213731e-02, 6.42734119e-01, 1.33252287e+00, -1.29308727e+00,  5.27181211e-01),
    D_(147.18, 20.1, 166.642, 28.0) // note: Same as nHeptane
{}


Foam::MDOR5e::MDOR5e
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


Foam::MDOR5e::MDOR5e(const dictionary& dict)
:
    MDOR5e()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::MDOR5e::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
