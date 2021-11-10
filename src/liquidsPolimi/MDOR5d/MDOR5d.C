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

#include "MDOR5d.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(MDOR5d, 0);
    addToRunTimeSelectionTable(liquidProperties, MDOR5d,);
    addToRunTimeSelectionTable(liquidProperties, MDOR5d, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MDOR5d::MDOR5d()
:
    liquidProperties
    (
        144.367,
        646.2,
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
    rho_(2.65569810e+02, 5.08947817e-01, 6.46200000e+02, 7.87427637e-01),
    pv_( 2.57963580e+01, -5.10477606e+03, -4.88967739e-01, -1.87684535e-02,  -5.04870837e-02),
    hl_(6.46200000e+02, 4.87092114e+05, 1.12062903e+00, -1.52732937e+00, 9.09676517e-01, -5.93414747e-02),
    Cp_
    (
        1.02620405e+03, -1.92541695e+00, 3.35937807e-02, -7.89192361e-05, 7.21540704e-08, 0
    ),
    h_
    (
        -7.20994589e+05, 9.43674255e+02, -7.84280479e-01, 1.13276523e-02, -2.03598500e-05, 1.45833343e-08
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
    mu_(-2.47442325e+01, 2.09102942e+03, 1.91321342e+00, -4.40797026e-26, -8.36002821e+00),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(0.2047, -0.0002326, 0.0, 0.0, 0.0, 0.0),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(8.54600000e+02, 3.57331491e-02, -1.27090382e+00, 6.22149458e+00, -6.34629831e+00, 2.54361868e+00),
    D_(147.18, 20.1, 144.367, 28.0) // note: Same as nHeptane
{}


Foam::MDOR5d::MDOR5d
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


Foam::MDOR5d::MDOR5d(const dictionary& dict)
:
    MDOR5d()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::MDOR5d::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
