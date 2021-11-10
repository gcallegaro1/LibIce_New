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

#include "vdiIC8H18.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiIC8H18, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiIC8H18,);
    addToRunTimeSelectionTable(liquidProperties, vdiIC8H18, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiIC8H18::vdiIC8H18()
:
    liquidProperties
    (
        114.231,
        543.96,
        2.5676e+6,
        0.468,
        0.266,
        165.78,
        1.4464e-2,
        372.39,
        0.0,
        0.3031,
        1.4051e+4
    ),
    rho_(0.24563, 0.27373, 0.2846, Tc()),
    pv_(50.3422, -3.2789e+03, -1.6111e+01, 7.426e-03, -9.1804e-14),
    hl_(42.901, 0.281, Tc(), W()*1e-03),
    Cp_(122.772, 7.9485e-01, -2.4977e-03, 3.5652e-06, W()*1e-03),
    h_(-176.029, -1.9025e-01, 9.4496e-05, W()),
    Cpg_(-21.703, 8.5849e-01, -5.5323e-04, 2.0892e-07, -3.7285e-11, W()*1e-03),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-15.042, 2.0021e+03, 3.7102e-02, -3.4486e-05),
    mug_(4.636, 2.0622e-01, -3.2545e-05),
    kappa_(-1.6144, 0.7698, 543.96),
    kappag_(-0.00622, 4.1978e-05, 7.7251e-08),
    sigma_(47.434, 1.1975, Tc()),
    D_(147.18, 20.1,  114.231, 28.0)

{}


Foam::vdiIC8H18::vdiIC8H18
(
    const liquidProperties& l,
    const thermophysicalFunctions::Yawsfunc8& density,
    const thermophysicalFunctions::Yawsfunc1& vapourPressure,
    const thermophysicalFunctions::Yawsfunc9& heatOfVapourisation,
    const thermophysicalFunctions::Yawsfunc2& heatCapacity,
    const thermophysicalFunctions::VDIfunc4& enthalpy,
    const thermophysicalFunctions::Yawsfunc3& idealGasHeatCapacity,
    const thermophysicalFunctions::VDIfunc5& secondVirialCoeff,
    const thermophysicalFunctions::Yawsfunc6& dynamicViscosity,
    const thermophysicalFunctions::Yawsfunc7& vapourDynamicViscosity,
    const thermophysicalFunctions::Yawsfunc10& thermalConductivity,
    const thermophysicalFunctions::Yawsfunc11& vapourThermalConductivity,
    const thermophysicalFunctions::Yawsfunc12& surfaceTension,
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


Foam::vdiIC8H18::vdiIC8H18(const dictionary& dict)
:
    vdiIC8H18()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiIC8H18::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
