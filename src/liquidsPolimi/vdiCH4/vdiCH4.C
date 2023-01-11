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

#include "vdiCH4.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiCH4, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiCH4,);
    addToRunTimeSelectionTable(liquidProperties, vdiCH4, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiCH4::vdiCH4()
:
    liquidProperties
    (
        16.04, // Molecular weight
        190.6, // Critical temperature
        4.6e+6, // Critical pressure
        0.09863, // Critical volume
        0.286, // Critical compressibility factor
        90.69, // Triple point temperature
        11700, // Triple point pressure
        111.51, // Normal boiling temperature
        0.0, // Dipole moment
        0.012, // Pitzer's accentric factor
        1.59e+4 // Solubility parameter, note: Same as nHeptane
    ),
    rho_(0.4648463, 0.02927, 197.615, 0.08805), //OK Gleichung 1
    pv_(-6.04112, 1.28338, -0.106025, -0.50416, Tc(), Pc()), //OK Gleichung 7
    hl_(623922.0, 0.18414, -0.003865, 0.125568, 0.024304, Tc()), //OK Gleichung 9
    Cp_(-4134.20, 191.902, -1.656379, 0.493543e-02, 0.000279e-03), //OK Gleichung 8
    h_(0.0, 0.0, 0.0, W()), //Not used by spray class
    Cpg_(1282.50, 2.828, 0.001308, -0.000879e-03, -0.000074e-03), //OK Gleichung 10
    B_(Tc(), Pc(), omega(), W()*1e-03), //OK
    mu_(-17.979, 547.20, 0.045839, -0.044361e-3, -0.395813e-6), //OK Gleichung 2
    mug_(-0.07759e-05, 0.50484e-07, -0.43101e-10, 0.03118e-12, -0.00981e-15), //OK Gleichung 3
    kappa_(0.4011, -0.19773e-02, -0.01440e-04, 0.22814e-07, -0.38138e-10), //OK Gleichung 4
    kappag_(8.15e-03, 0.008e-03, 0.351530e-06, -0.338650e-09, 0.140920e-12), //OK Gleichung 5    
    sigma_(0.03640, 1.14306, 0.0, 0.0, 0.0, Tc()), //OK Gleichung 6
    D_(147.18, 20.1, 170.338, 28.0) // note: Same as nHeptane 

{}


Foam::vdiCH4::vdiCH4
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


Foam::vdiCH4::vdiCH4(const dictionary& dict)
:
    vdiCH4()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiCH4::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
