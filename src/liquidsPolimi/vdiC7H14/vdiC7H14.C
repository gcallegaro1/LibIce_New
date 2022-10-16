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

#include "vdiC7H14.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiC7H14, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiC7H14,);
    addToRunTimeSelectionTable(liquidProperties, vdiC7H14, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiC7H14::vdiC7H14()
:
    liquidProperties
    (
        98.19,      // W
        572.1,      //- Critical temperature [K]
        2.92e+6,    //- Critical pressure [Pa]
        0.292,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
        154,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ?
        337.0,         //- Normal boiling temperature [K]
        0.0,         //- Dipole moment []
        0.284,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    rho_(2.4394289, 0.05034, 593.070, 0.11500),                         // VDIfunc8 // done

    pv_(-7.08538, 1.21014, -2.38601, -2.61046, Tc(), Pc()),               // VDIfunc1 // done

    hl_(491644, 0.37667, 0.001605, 0.001619, -0.002150, Tc()),          // VDIfunc9  // done

    Cp_(1341.6, -0.698, 0.008526, -0.000037e-2, 0),                // VDIfunc2 // done


    h_(1341.6, -0.698, 0.008526, -0.000037, 0, -995.0491974),         // VDIfunc13 // done-867.39

    Cpg_(-533.9, 7.589, -0.00407, 0.000784e-3, 0.000662e-3),          // VDIfunc3 // done

    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc

    mu_(-12.567, 1329.54, 0.002204, 0.001082e-3, 0.0),                  // VDIfunc6 //done

    mug_(-0.07951e-5, 0.26416e-7, -0.06422e-10, 0, 0),            // VDIfunc7   //done

    kappa_(0.1812, -0.01850e-2, -0.00234e-4, 0.00616e-7, -0.00587e-10), //done

    kappag_(-10.62e-3, 0.064e-3, 0.051310e-6, 0, 0),                   // VDIfunc11   // done

    sigma_(0.06306, 1.35225, 0, 0, 0, Tc()),                      // VDIfunc12 // done

    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdiC7H14::vdiC7H14
(
    const liquidProperties& l,
    const thermophysicalFunctions::VDIfunc8& density,
    const thermophysicalFunctions::VDIfunc1& vapourPressure,
    const thermophysicalFunctions::VDIfunc9& heatOfVapourisation,
    const thermophysicalFunctions::VDIfunc2& heatCapacity,
   // const thermophysicalFunctions::VDIfunc4& enthalpy,
    const thermophysicalFunctions::VDIfunc13& enthalpy,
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


Foam::vdiC7H14::vdiC7H14(const dictionary& dict)
:
    vdiC7H14()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiC7H14::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
