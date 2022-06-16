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

#include "vdiNC11H24.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiNC11H24, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiNC11H24,);
    addToRunTimeSelectionTable(liquidProperties, vdiNC11H24, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiNC11H24::vdiNC11H24()
:
    liquidProperties
    (
        156.31, // ok
        639.0, // ok         //- Critical temperature [K]
        1.95e+6, // ok         //- Critical pressure [Pa]
        0.69,         //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
        247.541,         //- Triple point temperature [K]
        0.4460558308906604,         //- Triple point pressure [Pa]
        469.04999999999995,         //- Normal boiling temperature [K]
        0.0,         //- Dipole moment []
        0.5390371013718567,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5]
    ),
    rho_(0.7617715, 0.02904, 664.806, 0.10065),                         // VDIfunc8 // done
    pv_(-8.6594, 1.17168, -4.82909, -7.1107, Tc(), Pc()),               // VDIfunc1
    hl_(463304, 0.41354, -0.009892, -0.01150, 0.004788, Tc()),          // VDIfunc9 // done
    Cp_(1196.8, 3.441, 0.0, 0.0, 0.0),                                  // VDIfunc2 // done
    h_(-3.68356475e+02, -2.79001270e-02, 5.56526546e-04, W()),         // VDIfunc4 // done
    Cpg_(-3.2, 6.533, -0.003466, 0.000704e-3, -0.000099e-03),          // VDIfunc3 // done
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc5 // done
    mu_(-12.028, 1528.29, -0.000131, 0.001657e-03, 0.0),                  // VDIfunc6 // done
    mug_(-0.09673e-05, 0.18199e-07, -0.00624e-10, 0.0, 0.0),            // VDIfunc7 // done
    kappa_(0.2053, -0.02477e-02, 0.00062e-04, -0.00165e-7, 0.00147e-10),    // VDIfunc10 // done
    kappag_(-6.24e-03, 0.023e-03, 0.08107e-06, 0.0, 0.0),                   // VDIfunc11 // done
    sigma_(0.05555, 1.32037, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // done
    D_(147.18, 20.1,  156.31, 28.0)

{}


Foam::vdiNC11H24::vdiNC11H24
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


Foam::vdiNC11H24::vdiNC11H24(const dictionary& dict)
:
    vdiNC11H24()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiNC11H24::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
