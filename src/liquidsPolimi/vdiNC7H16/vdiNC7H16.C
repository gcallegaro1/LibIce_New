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

#include "vdiNC7H16.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiNC7H16, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiNC7H16,);
    addToRunTimeSelectionTable(liquidProperties, vdiNC7H16, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiNC7H16::vdiNC7H16()
:
    liquidProperties
    (
        100.204,
        540.20,
        2.74e+6,
        0.428,
        0.261,
        182.57,
        1.8269e-1,
        371.58,
        0.0,
        0.3495,
        1.52e+4
    ),
    rho_(5.2745973, 0.07741, 557.342, 0.13673),
    pv_(-7.6299, 1.32281, -3.7472, -1.7724, Tc(), Pc()),
    hl_(499720.0, 0.39266, -0.005169, -0.003931, 0.005262, Tc()),
    Cp_(1925.0, -0.238, 0.001105, 0.001081e-02, 0.0),
    h_(-144.67, -1.7028e-01, 8.4057e-05, W()),
    Cpg_(-104.9, 6.982, -0.003907, 0.000844e-03, -0.000154e-03),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-12.805, 1237.54, 0.001869, 0.002546e-03, 0.0),
    mug_(-0.05425e-05, 0.22117e-07, -0.02853e-10, 0.0, 0.0),
    kappa_(0.2149, -0.02998e-02, -0.0003e-04, 0.00103e-07, -0.0012e-10),
    kappag_(-7.22e-03, 0.027e-03, 0.07379e-06, 0.0, 0.0),
    sigma_(0.05422, 1.25287, 0.0, 0.0, 0.0, Tc()),
    D_(147.18, 20.1, 100.204, 28.0)

{}


Foam::vdiNC7H16::vdiNC7H16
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


Foam::vdiNC7H16::vdiNC7H16(const dictionary& dict)
:
    vdiNC7H16()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiNC7H16::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
