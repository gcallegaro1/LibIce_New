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

#include "vdiC10H20.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiC10H20, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiC10H20,);
    addToRunTimeSelectionTable(liquidProperties, vdiC10H20, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiC10H20::vdiC10H20()
:
    liquidProperties
    (
        140.2658,      // W
        667,      //- Critical temperature [K]
        2560e3,    //- Critical pressure [Pa]
        0.528,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
        198.42,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ?
        440.0,         //- Normal boiling temperature [K]
        0.0,         //- Dipole moment []
        0.274,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),

    rho_(2.9649410, 0.05518, 695.63, 0.12879),                         // VDIfunc8 // done

    pv_(-6.28080, -0.46577, -3.42217, -1.55875, Tc(), Pc()),               // VDIfunc1 // done

    hl_(467636, 0.4679, -0.023102, 0.026884, -0.011589, Tc()),          // VDIfunc9  // done

    Cp_(1383.2, -0.371, 0.007357, -0.000001e-2, 0),                // VDIfunc2 // done

    h_(1383.2, -0.371, 0.007357, -0.000001e-2, 0, -46558.5341),         // VDIfunc13 // done-867.39

    Cpg_(-450.4, 7.717, -0.004522, 0.001015e-3, -0.004844e-3),          // VDIfunc3 // done

    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc

    mu_(-14.168, 1861.59, 0.003161, 0.002900e-3, 0),                  // VDIfunc6 //done

    mug_(-0.04605e-5, 0.2123e-7, 0.05550e-10, 0, 0),            // VDIfunc7   //done

    kappa_(0.1652, -0.01888e-2, 0.00085e-4, -0.00187e-7, 0.00149e-10), //done

    kappag_(-10.94e-3, 0.061e-3, 0.035720e-6, 0e-9, 0.0e-12),                   // VDIfunc11   // done

    sigma_(0.05898, 1.35018, 0, 0, 0, Tc()),                       // VDIfunc12 // done

    D_(147.18, 20.1, 72.15, 28.0)


{}


Foam::vdiC10H20::vdiC10H20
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


Foam::vdiC10H20::vdiC10H20(const dictionary& dict)
:
    vdiC10H20()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiC10H20::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
