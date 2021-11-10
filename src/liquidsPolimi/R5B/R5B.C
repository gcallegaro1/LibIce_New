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

#include "R5B.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(R5B, 0);
    addToRunTimeSelectionTable(liquidProperties, R5B,);
    addToRunTimeSelectionTable(liquidProperties, R5B, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::R5B::R5B()
:
    liquidProperties
    (
        248.5,
        790.2,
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
    pv_(1.49739244e+02, -1.36294660e+04, -1.96908594e+01, 5.54319423e-02, 8.21773394e-01),
    hl_(7.90220000e+02, 4.72961327e+05, 1.24505943e+00, -1.20353631e+00, 1.29372512e-01, 3.02937103e-01),
    Cp_
    (
        -2.40593984e+01, 5.77923098e+00, -2.30960484e-03, 2.65224550e-08, -3.33017674e-11, 1.55030787e-14
    ),
    h_
    ( 
        -1.43711028e+06,  -2.40857416e+01,   2.88914706e+00,  -7.67287159e-04,   6.31119889e-10,  -2.53785241e-13    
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
    mu_(-4.20281120e+01, 3.26382380e+03, 1.15043074e+01, -1.38656127e+01, 1.85517541e-01),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(1.95785945e-03, -3.51260628e-05, 2.48039514e-07, -1.57691455e-10, 1.35179531e-13,  -4.68295674e-17),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(7.90220000e+02, 6.38549722e-02,   1.67470486e+00,  -1.39682101e+00,   1.56232332e+00,  -5.81317439e-01),
    D_(147.18, 20.1, 248.5, 28.0) // note: Same as nHeptane
{}


Foam::R5B::R5B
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


Foam::R5B::R5B(const dictionary& dict)
:
    R5B()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::R5B::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
