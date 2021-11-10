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

#include "MDOR5b.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(MDOR5b, 0);
    addToRunTimeSelectionTable(liquidProperties, MDOR5b,);
    addToRunTimeSelectionTable(liquidProperties, MDOR5b, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MDOR5b::MDOR5b()
:
    liquidProperties
    (
        254.432,
        779.7,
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
    rho_(2.68714854e+02, 4.93614865e-01, 7.79700000e+02, 8.36304172e-01),
    pv_( 3.83262653e+01, -8.17498576e+03, -2.02473511e+00, 1.98458666e-02, -4.11652953e+00),
    hl_(7.79700000e+02, 4.53608463e+05, 1.34398586e+00, -1.92895754e+00, 1.36903805e+00, -3.23238010e-01),
    Cp_
    (
        1.04607190e+03, -8.60717862e-01, 2.40801758e-02, -4.84411422e-05, 3.45336208e-08, 0
    ),
    h_
    (
        -7.10073719e+05, 9.79376872e+02, -4.01011088e-01, 8.80482815e-03, -1.39340130e-05, 8.02885155e-09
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
    mu_(-1.10125229e+01, 5.59781800e+03, 5.53253096e+01, -1.53056183e+02, 1.33983736e-01),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(0.2047, -0.0002326, 0.0, 0.0, 0.0, 0.0),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(8.54600000e+02, 5.47903593e-02, 9.91663575e-01, 4.08152844e-01, -3.42747880e-01, 1.77186096e-01),
    D_(147.18, 20.1, 254.432, 28.0) // note: Same as nHeptane
{}


Foam::MDOR5b::MDOR5b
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


Foam::MDOR5b::MDOR5b(const dictionary& dict)
:
    MDOR5b()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::MDOR5b::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
