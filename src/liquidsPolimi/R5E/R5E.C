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

#include "R5E.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(R5E, 0);
    addToRunTimeSelectionTable(liquidProperties, R5E,);
    addToRunTimeSelectionTable(liquidProperties, R5E, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::R5E::R5E()
:
    liquidProperties
    (
        155.314,
        674.23,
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
    pv_(1.31583828e+02, -1.02463273e+04, -1.70343507e+01, 1.22966819e-02, 1.01760508e+00),
    hl_(6.74230000e+02, 5.42442252e+05, 1.66513286e+00, -2.59717224e+00, 1.69040925e+00, -2.82199705e-01),
    Cp_
    (
        -1.02708511e+02, 5.97494439e+00, -2.35208553e-03, -3.45292516e-07, 3.89530500e-10, -1.70231374e-13
    ),
    h_
    (
        -1.05410294e+06, -1.13738336e+02, 3.03757000e+00, -9.02493323e-04, 6.71390768e-08, -2.55131874e-11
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
    mu_(-2.63434135e+01, 2.27565691e+03, 2.12896725e+00, 2.00725211e-27, 4.60783033e+00),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(-1.82040128e-03, 5.37684302e-06, 1.15015317e-07, 4.01589845e-12, 5.76857312e-14, -5.37290846e-17),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(6.74230000e+02, 4.39298911e-02, -3.00437337e-01, 3.78191076e+00, -3.88212226e+00, 1.58863783e+00),
    D_(147.18, 20.1, 155.314, 28.0) // note: Same as nHeptane
{}


Foam::R5E::R5E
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


Foam::R5E::R5E(const dictionary& dict)
:
    R5E()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::R5E::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
