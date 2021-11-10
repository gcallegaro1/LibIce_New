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

#include "vdiC12H26.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiC12H26, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiC12H26,);
    addToRunTimeSelectionTable(liquidProperties, vdiC12H26, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiC12H26::vdiC12H26()
:
    liquidProperties
    (
        170.338,
        658.0,
        1.82e+6,
        0.716,
        0.238,
        263.57,
        6.152e-1,
        489.47,
        0.0,
        0.5764,
        1.59e+4
    ),
    rho_(1.7011294, 0.04326, 682.388, 0.11512),
    pv_(-8.6594, 1.17168, -4.82909, -7.1107, Tc(), Pc()),
    hl_(454111.0, 0.40583, 0.007014, -0.011959, 0.006279, Tc()),
    Cp_(1392.3, 2.755, 0.0, 0.0, 0.0),
    h_(-222.627, -2.7066e-01, 1.3662e-04, W()),
    Cpg_(-4.5, 6.539, -0.003487, 0.000713e-03, -0.000226e-03),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-12.301, 1643.8, 0.000353, 0.001318e-03, 0.0),
    mug_(-0.11853e-05, 0.18014e-07, -0.00876e-10, 0.0, 0.0),
    kappa_(0.1994, -0.01715e-02, -0.00259e-04, 0.0048e-07, -0.0033e-10),
    kappag_(-7.22e-03, 0.027e-03, 0.07379e-06, 0.0, 0.0),
    sigma_(0.05549, 1.32644, 0.0, 0.0, 0.0, Tc()),
    D_(147.18, 20.1, 170.338, 28.0) // note: Same as nHeptane

{}


Foam::vdiC12H26::vdiC12H26
(
    const liquidProperties& l,
    const thermophysicalFunctions::VDIfunc8& density,
    const thermophysicalFunctions::VDIfunc1& vapourPressure,
    const thermophysicalFunctions::VDIfunc9& heatOfVapourisation,
    const thermophysicalFunctions::VDIfunc2& heatCapacity,
    const thermophysicalFunctions::VDIfunc4& enthalpy,
    const thermophysicalFunctions::VDIfunc3& idealGasHeatCapacity,
    const thermophysicalFunctions::VDIfunc5& secondVirialCoeff,
    const thermophysicalFunctions::VDIfunc6& dynamicViscosity,
    const thermophysicalFunctions::VDIfunc7& vapourDynamicViscosity,
    const thermophysicalFunctions::VDIfunc10& thermalConductivity,
    const thermophysicalFunctions::VDIfunc11& vapourThermalConductivity,
    const thermophysicalFunctions::VDIfunc12& surfaceTension,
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


Foam::vdiC12H26::vdiC12H26(const dictionary& dict)
:
    vdiC12H26()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiC12H26::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
