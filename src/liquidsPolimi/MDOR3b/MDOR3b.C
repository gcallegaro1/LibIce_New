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

#include "MDOR3b.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(MDOR3b, 0);
    addToRunTimeSelectionTable(liquidProperties, MDOR3b,);
    addToRunTimeSelectionTable(liquidProperties, MDOR3b, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MDOR3b::MDOR3b()
:
    liquidProperties
    (
        216.903,
        740.5,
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
    rho_(2.60581011e+02, 4.91021945e-01, 7.40500000e+02, 7.99795730e-01),
    pv_(3.09086064e+01, -6.86341831e+03, -1.08545311e+00, -2.08706699e-02, -3.72233114e+00),
    hl_(7.40500000e+02, 4.61631321e+05, 1.30105722e+00, -1.87013885e+00, 1.28527341e+00, -2.59186221e-01),
    Cp_
    (
        1.08913893e+03, -1.73940677e+00, 2.87802902e-02, -5.95481879e-05, 4.48309077e-08, 0
    ),
    h_
    (
       -7.11968532e+05,   1.00390796e+03,  -6.81789393e-01,   9.68706428e-03,  -1.54341513e-05,   9.23077041e-09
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
    mu_(-1.16471609e+01, 4.84648512e+03, 4.62693937e+01, -1.27695110e+02, 1.34048424e-01),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(0.2047, -0.0002326, 0.0, 0.0, 0.0, 0.0),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(8.54600000e+02, 6.55183041e-02, 2.14816654e+00,  -2.57336285e+00,  2.72337714e+00,  -1.01902994e+00),
    D_(147.18, 20.1, 216.903, 28.0) // note: Same as nHeptane
{}


Foam::MDOR3b::MDOR3b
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


Foam::MDOR3b::MDOR3b(const dictionary& dict)
:
    MDOR3b()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::MDOR3b::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
