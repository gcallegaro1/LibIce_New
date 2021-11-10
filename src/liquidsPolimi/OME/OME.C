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

#include "OME.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(OME, 0);
    addToRunTimeSelectionTable(liquidProperties, OME,);
    addToRunTimeSelectionTable(liquidProperties, OME, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::OME::OME()
:
    liquidProperties
    (
        76.0944,     //-
        480.6,       //-
        39.50e5,     //-
        0.271,        //- ok
        0.22,        //- maybe
        168.01,      //- ok
        8.7467e-2,   //- UNKNOWN
        315,      //- maybe
        0.0,         //-
        0.27,      //- unknown
        1.6052e+4    //- unknown
    ),
    rho_( 6.41848303e+00,   7.86394800e-02,   4.80600000e+02,   1.25224401e-01),    // done
    pv_(  1.38846937e+001,  -2.84158999e+003,   1.17017106e+000,  -3.21747817e-303,   1.12138014e+002), // done
    hl_(4.80600000e+02,   5.30000000e+05,   3.87950000e-01,   0.00000000e+00,   0.00000000e+00,   0.00000000e+00), // done
    Cp_ // done
    (
        -3.63016069e+04,  5.84263177e+02, -3.57368933e+00, 1.07571254e-02, -1.58250931e-05, 9.13943604e-09
    ),
    h_ // done
    (
        -5.86297895e+06, 1.14238903e+04, -7.93665294e+01, 3.06900350e-01, -5.71121543e-04, 4.22460840e-07
    ),
    Cpg_(1.3, 5.398, -0.003723, 0.001073e-3, -0.000298e-3), // tbd
    B_ // same as methanol
    (
       -0.0199737844079645,
        19.3496036452157,
       -3342487.98452032,
        2.40808938268523e+19,
       -6.85787404032208e+21
    ),
    mu_(1.25129743e+01,   3.17701138e+00,  -3.63060790e+00,  -1.11547164e-25,  -3.63472215e+01), // done
    mug_(-0.03782e-5, 0.26432e-7, -0.00784e-10, 0, 0), // tbd
    kappa_(  1.77706965e-01,   1.12622207e-03,  -1.13075908e-05,   4.03436268e-08,  -6.94193644e-11,   4.61659382e-14), // done
    kappag_(-3.52e-3, 0.023e-3, 0.093530e-6, 0, 0), // tbd
    sigma_(6.93221229e+02, 5.04213731e-02, 6.42734119e-01, 1.33252287e+00, -1.29308727e+00,  5.27181211e-01), // done
    D_(147.18, 20.1, 76.0944, 28.0) // note: Same as nHeptane
{}


Foam::OME::OME
(
    const liquidProperties& l,
    const thermophysicalFunctions::NSRDS5& density,
    const thermophysicalFunctions::NSRDS1& vapourPressure,
    const thermophysicalFunctions::NSRDS6& heatOfVapourisation,
    const thermophysicalFunctions::NSRDS0& heatCapacity,
    const thermophysicalFunctions::NSRDS0& enthalpy,
    const thermophysicalFunctions::VDIfunc3& idealGasHeatCapacity,
    const thermophysicalFunctions::NSRDS4& secondVirialCoeff,
    const thermophysicalFunctions::NSRDS1& dynamicViscosity,
    const thermophysicalFunctions::VDIfunc7& vapourDynamicViscosity,
    const thermophysicalFunctions::NSRDS0& thermalConductivity,
    const thermophysicalFunctions::VDIfunc11& vapourThermalConductivity,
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


Foam::OME::OME(const dictionary& dict)
:
    OME()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::OME::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
