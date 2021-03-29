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
    pv_(-7.6299, 1.32281, -3.7472, -1.7724, Tc(), Pc()),
    Cp_(1925.0, -0.238, 0.001105, 0.001081e-02, 0.0),
    Cpg_(-104.9, 6.982, -0.003907, 0.000844e-03, -0.000154e-03),
    h_(-144.67, -1.7028e-01, 8.4057e-05, W()),
    B_(Tc(), Pc(), omega(), W()*1e-03),
    mu_(-12.805, 1237.54, 0.001869, 0.002546e-03, 0.0),
    mug_(-0.05425e-05, 0.22117e-07, -0.02853e-10, 0.0, 0.0),
    rho_(5.2745973, 0.07741, 557.342, 0.13673),
    hl_(499720.0, 0.39266, -0.005169, -0.003931, 0.005262, Tc()),
    K_(0.2149, -0.02998e-02, -0.0003e-04, 0.00103e-07, -0.0012e-10),
    Kg_(-5.44e-03, 0.033e-03, 0.08802e-06, 0.0, 0.0),
    sigma_(0.05422, 1.25287, 0.0, 0.0, 0.0, Tc()),
/*
    rho_(61.38396836, 0.26211, 540.2, 0.28141),
    pv_(87.829, -6996.4, -9.8802, 7.2099e-06, 2.0),
    hl_(540.20, 499121.791545248, 0.38795, 0.0, 0.0, 0.0),
    Cp_
    (
        540.20,
        6.11976102401216,
        3137.69909384855,
        182.274175063868,
       -254.530511150515
    ),
    h_
    (
       -3.1469964e+6,
        7.3072e+3,
       -3.52884e+1,
        1.10637e-1,
       -1.634831e-4,
        9.64941e-8
    ),
    Cpg_(1199.05392998284, 3992.85457666361, 1676.6, 2734.42177956968, 756.4),
    B_
    (
        0.00274040956448844,
       -2.90407568560137,
       -440900.562851782,
       -8.78208454752305e+17,
        1.28238393676899e+20
    ),
    mu_(-24.451, 1533.1, 2.0087, 0.0, 0.0),
    mug_(6.672e-08, 0.82837, 85.752, 0.0),
    K_(0.215, -0.000303, 0.0, 0.0, 0.0, 0.0),
    Kg_(-0.070028, 0.38068, -7049.9, -2400500.0),
    sigma_(540.20, 0.054143, 1.2512, 0.0, 0.0, 0.0),*/
    D_(147.18, 20.1, 100.204, 28.0)
{}


Foam::vdiNC7H16::vdiNC7H16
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


Foam::vdiNC7H16::vdiNC7H16(Istream& is)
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


Foam::vdiNC7H16::vdiNC7H16(const dictionary& dict)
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


Foam::vdiNC7H16::vdiNC7H16(const vdiNC7H16& liq)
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
