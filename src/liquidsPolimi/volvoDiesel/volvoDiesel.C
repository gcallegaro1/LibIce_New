/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

#include "volvoDiesel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(volvoDiesel, 0);
    addToRunTimeSelectionTable(liquidProperties, volvoDiesel,);
    addToRunTimeSelectionTable(liquidProperties, volvoDiesel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::volvoDiesel::volvoDiesel()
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
    pv_(-8.6594, 1.17168, -4.82909, -7.1107, Tc(), Pc()),
    Cp_(1392.3, 2.755, 0.0, 0.0, 0.0),
    Cpg_(-4.5, 6.539, -0.003487, 0.000713e-03, -0.000226e-03),
    h_(-222.627, -2.7066e-01, 1.3662e-04, W()),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-12.301, 1643.8, 0.000353, 0.001318e-03, 0.0),
    mug_(-0.11853e-05, 0.18014e-07, -0.00876e-10, 0.0, 0.0),
    rho_(1.7011294, 0.04326, 682.388, 0.11512),
    hl_(454111.0, 0.40583, 0.007014, -0.011959, 0.006279, Tc()),
    K_(0.1994, -0.01715e-02, -0.00259e-04, 0.0048e-07, -0.0033e-10),
    Kg_(-7.22e-03, 0.027e-03, 0.07379e-06, 0.0, 0.0),
    sigma_(0.05549, 1.32644, 0.0, 0.0, 0.0, Tc()),
/*    rho_(60.53982858, 0.25511, 658.0, 0.29368),
    pv_(137.47, -11976.0, -16.698, 8.0906e-06, 2.0),
    hl_(658.0, 454020.829174935, 0.40681, 0.0, 0.0, 0.0),
    Cp_(2983.53861146661, -8.0352006011577, 0.018207916025784, 0.0, 0.0, 0.0),
    h_
    (
       -2755166.83820769,
        2983.53861146661,
       -4.01760030057885,
        0.00606930534192801,
        0.0,
        0.0
    ),
    Cpg_(1250.16144371778, 3894.02247296552, 1715.5, 2650.67101879792, 777.5),
    B_
    (
        0.00516619896910848,
       -6.40491258556517,
       -295295.236529723,
       -3.22147729807794e+19,
        8.78195117941974e+21
    ),
    mu_(-20.607, 1943, 1.3205, 0.0, 0.0),
    mug_(6.344e-08, 0.8287, 219.5, 0.0),
    K_(0.2047, -0.0002326, 0.0, 0.0, 0.0, 0.0),
    Kg_(5.719e-06, 1.4699, 579.4, 0.0),
    sigma_(658.0, 0.055493, 1.3262, 0.0, 0.0, 0.0),*/
    D_(147.18, 20.1, 170.338, 28.0) // note: Same as nHeptane
{}


Foam::volvoDiesel::volvoDiesel
(
    const liquidProperties& l,
    const VDIfunc8& density,
    const VDIfunc1& vapourPressure,
    const VDIfunc9& heatOfVapourisation,
    const VDIfunc2& heatCapacity,
    const VDIfunc4& enthalpy,
    const VDIfunc3& idealGasHeatCapacity,
    const VDIfunc5& secondVirialCoeff,
    const VDIfunc6& dynamicViscosity,
    const VDIfunc7& vapourDynamicViscosity,
    const VDIfunc10& thermalConductivity,
    const VDIfunc11& vapourThermalConductivity,
    const VDIfunc12& surfaceTension,
    const APIdiffCoefFunc& vapourDiffussivity
)
:
    liquidProperties(l),
    pv_(vapourPressure),
    Cp_(heatCapacity),
    Cpg_(idealGasHeatCapacity),
    h_(enthalpy),
    B_(secondVirialCoeff),
    mu_(dynamicViscosity),
    mug_(vapourDynamicViscosity),
    rho_(density),
    hl_(heatOfVapourisation),
    K_(thermalConductivity),
    Kg_(vapourThermalConductivity),
    sigma_(surfaceTension),
    D_(vapourDiffussivity)
{}


Foam::volvoDiesel::volvoDiesel(Istream& is)
:
    liquidProperties(is),
    pv_(is),
    Cp_(is),
    Cpg_(is),
    h_(is),
    B_(is),
    mu_(is),
    mug_(is),
    rho_(is),
    hl_(is),
    K_(is),
    Kg_(is),
    sigma_(is),
    D_(is)
{}


Foam::volvoDiesel::volvoDiesel(const dictionary& dict)
:
    liquidProperties(dict),
    pv_(dict.subDict("pv")),
    Cp_(dict.subDict("Cp")),
    Cpg_(dict.subDict("Cpg")),
    h_(dict.subDict("h")),
    B_(dict.subDict("B")),
    mu_(dict.subDict("mu")),
    mug_(dict.subDict("mug")),
    rho_(dict.subDict("rho")),
    hl_(dict.subDict("hl")),
    K_(dict.subDict("K")),
    Kg_(dict.subDict("Kg")),
    sigma_(dict.subDict("sigma")),
    D_(dict.subDict("D"))
{}


Foam::volvoDiesel::volvoDiesel(const volvoDiesel& liq)
:
    liquidProperties(liq),
    pv_(liq.pv_),
    Cp_(liq.Cp_),
    Cpg_(liq.Cpg_),
    h_(liq.h_),
    B_(liq.B_),
    mu_(liq.mu_),
    mug_(liq.mug_),
    rho_(liq.rho_),
    hl_(liq.hl_),
    K_(liq.K_),
    Kg_(liq.Kg_),
    sigma_(liq.sigma_),
    D_(liq.D_)
{}


// ************************************************************************* //
