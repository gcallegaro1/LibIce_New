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

#include "R5D.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(R5D, 0);
    addToRunTimeSelectionTable(liquidProperties, R5D,);
    addToRunTimeSelectionTable(liquidProperties, R5D, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::R5D::R5D()
:
    liquidProperties
    (
        985.336,
        1095.8,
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
    pv_(8.32752554e+01, -2.05623972e+04, -7.24733031e+00, 4.55351570e+01, -7.58246405e+00),
    hl_(1.09580000e+03, 4.18339849e+05, 8.49287692e-01, 2.49183173e-01, -1.29635781e+00, 6.85817443e-01),
    Cp_
    (
        8.97143133e+01, 5.88524760e+00, -2.31674074e-03, 2.40515221e-08, -1.65667138e-11,  4.39347181e-15),
    h_
    (
        -2.63619083e+06, 9.03501262e+01, 2.93997727e+00, -7.66932900e-04, 2.36022677e-10,  -7.74856298e-14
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
    mu_(-1.36488730e+02, 1.02173347e+04, 1.77419855e+01,  -3.77884857e-26, 9.15910385e+00),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(-7.29701012e-03, 3.14882424e-05, 2.24425960e-08, 3.14603785e-10, -2.39967244e-13, 6.87505375e-17),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(1.09580000e+03, 7.32290651e-02, 1.02651406e+00, 3.60564658e-01, -3.39857139e-01, 1.90978688e-01),
    D_(147.18, 20.1, 985.336, 28.0) // note: Same as nHeptane
{}


Foam::R5D::R5D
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


Foam::R5D::R5D(const dictionary& dict)
:
    R5D()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::R5D::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
