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

#include "R5C.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(R5C, 0);
    addToRunTimeSelectionTable(liquidProperties, R5C,);
    addToRunTimeSelectionTable(liquidProperties, R5C, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::R5C::R5C()
:
    liquidProperties
    (
        382.2,
        909.73,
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
    rho_(61.94656776, 0.25442, 720.6, 0.3238),
    pv_(2.05854521e+02, -2.27070039e+04, -2.54273384e+01, 1.46572787e-04, 1.57098245e+00),
    hl_( 9.09730000e+02, 4.22712792e+05, 7.04662068e-01, 4.44001298e-01, -1.61334351e+00,   9.31465230e-01),
    Cp_
    (
        2.13149074e+00, 5.85171323e+00, -2.30986416e-03, 1.73625020e-08, -1.48284143e-11,  4.92711120e-15
    ),
    h_
    (
        -1.84620677e+06,   2.36732432e+00,   2.92456500e+00,  -7.66802434e-04,   1.33045222e-10,  -4.95158100e-14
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
    mu_( -3.90848551e+01,  3.94705791e+03,  3.84290010e+00, 4.85000405e-27,  -5.84281418e-01),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_( 4.35048049e-03, -6.82364378e-05,   3.89765170e-07,  -4.11958894e-10,  3.96726091e-13,  -1.50253780e-16),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(9.09730000e+02, 6.23875754e-02, 1.01072496e+00, 3.75961550e-01, -3.18790584e-01, 1.67554719e-01),
    D_(147.18, 20.1, 382.2, 28.0) // note: Same as nHeptane
{}


Foam::R5C::R5C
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


Foam::R5C::R5C(const dictionary& dict)
:
    R5C()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::R5C::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
