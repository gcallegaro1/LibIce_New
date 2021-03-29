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

#include "VDIIC8H18.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(VDIIC8H18, 0);
    addToRunTimeSelectionTable(liquidProperties, VDIIC8H18,);
    addToRunTimeSelectionTable(liquidProperties, VDIIC8H18, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::VDIIC8H18::VDIIC8H18()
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
    pv_(50.3422, -3.2789e+03, -1.6111e+01, 7.426e-03, -9.1804e-14),
    Cp_(122.772, 7.9485e-01, -2.4977e-03, 3.5652e-06, W()*1e-03),
    Cpg_(-21.703, 8.5849e-01, -5.5323e-04, 2.0892e-07, -3.7285e-11, W()*1e-03),
    h_(-176.029, -1.9025e-01, 9.4496e-05, W()),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-15.042, 2.0021e+03, 3.7102e-02, -3.4486e-05),
    mug_(4.636, 2.0622e-01, -3.2545e-05),
    rho_(0.24563, 0.27373, 0.2846, Tc()),
    hl_(42.901, 0.281, Tc(), W()*1e-03),
    K_(-1.6144, 0.7698, 543.96),
    Kg_(-0.00622, 4.1978e-05, 7.7251e-08),
    sigma_(47.434, 1.1975, Tc()),
    D_(147.18, 20.1, 114.231, 28.0) // note: Same as nHeptane
{}


Foam::VDIIC8H18::VDIIC8H18
(
    const liquidProperties& l,
    const Yawsfunc8& density,
    const Yawsfunc1& vapourPressure,
    const Yawsfunc9& heatOfVapourisation,
    const Yawsfunc2& heatCapacity,
    const VDIfunc4& enthalpy,
    const Yawsfunc3& idealGasHeatCapacity,
    const VDIfunc5& secondVirialCoeff,
    const Yawsfunc6& dynamicViscosity,
    const Yawsfunc7& vapourDynamicViscosity,
    const Yawsfunc10& thermalConductivity,
    const Yawsfunc11& vapourThermalConductivity,
    const Yawsfunc12& surfaceTension,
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


Foam::VDIIC8H18::VDIIC8H18(Istream& is)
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


Foam::VDIIC8H18::VDIIC8H18(const dictionary& dict)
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


Foam::VDIIC8H18::VDIIC8H18(const VDIIC8H18& liq)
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
