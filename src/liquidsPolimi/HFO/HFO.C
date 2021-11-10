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

#include "HFO.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(HFO, 0);
    addToRunTimeSelectionTable(liquidProperties, HFO,);
    addToRunTimeSelectionTable(liquidProperties, HFO, dictionary);    
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::HFO::HFO()
:
    liquidProperties
    (
        226.446,
        854.0,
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
    pv_(1.92078296e+02,  -2.02875772e+04,  -2.35620378e+01, 2.56207457e-05, 1.80719232e+00),
    hl_(720.60, 430654.548987397, 0.4122, 0.0, 0.0, 0.0),
    Cp_
    (
       -2.59393072e+02,
        5.33572502e+00,
       -2.30739025e-03,
        2.13765457e-08,
       -2.65550940e-11,
        1.18156238e-14
    ),
    h_
    (
       -1.21379577e+06,  
       -1.84363973e+02,   
        2.22269468e+00,   
        3.62775649e-04,
       -1.28524238e-06,
        5.38722715e-10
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
    mu_(-3.94156273e+01, 3.73244219e+03, 3.89602860e+00, 8.27149395e-27, 6.95379404e-01),
    mug_(1.2463e-07, 0.7322, 395.0, 6000.0),
    kappa_(8.99186042e-02, -9.34841730e-04, 3.81522263e-06,-6.89063179e-09, 6.40219593e-12, -2.31936900e-15),
    kappag_(3.075e-06, 1.552, 678.0, 0.0),
    sigma_(8.54600000e+02,   6.23580767e-02,   1.13552262e+00,   9.85307224e-02,  -8.69485284e-02,   9.98271504e-02),
    D_(147.18, 20.1, 226.446, 28.0) // note: Same as nHeptane
{}

Foam::HFO::HFO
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
    const thermophysicalFunctions::APIdiffCoef& vapourDiffussivity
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
    D_(vapourDiffussivity)
{}



Foam::HFO::HFO(const dictionary& dict)
:
    HFO()
{
    readIfPresent(*this, dict);
}



void Foam::HFO::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}



// ************************************************************************* //
