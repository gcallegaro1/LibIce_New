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

#include "vdiPentC10H20.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiPentC10H20, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiPentC10H20,);
    addToRunTimeSelectionTable(liquidProperties, vdiPentC10H20, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiPentC10H20::vdiPentC10H20()
:
    liquidProperties
    (
        140.2658,      // W
        617,      //- Critical temperature [K]
        2.2e+6,    //- Critical pressure [Pa]
        0.584,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
        207,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ?
        440.0,         //- Normal boiling temperature [K]
        0.0,         //- Dipole moment []
        0.274,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    rho_(0.7605254, 0.02786, 688.071, 0.111075),                         // VDIfunc8 // done

    pv_(-6.88574, -0.24423, -4.18239, -0.86977, Tc(), Pc()),               // VDIfunc1 // done

    hl_(500792, 0.64010, -0.223638, -0.161935, 0.276839, Tc()),          // VDIfunc9  // done

    Cp_(588.4, 4.513, 0.0, 0, 0),                // VDIfunc2 // done


    h_(588.4, 4.513, 0.0, 0, 0, -1239.127335),         // VDIfunc13 // done-867.39

    Cpg_(-293.9, 7.025, -0.003913, 0.000833e-3, 0.000786e-3),          // VDIfunc3 // done

    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc

    mu_(-13.441, 1600.47, 0.00469, -0.002159e-3, 0.0),                  // VDIfunc6 //done

    mug_(0.10176e-5, 0.10630e-7, 0.1884e-10, -0.01918e-12, 0.00597e-15),            // VDIfunc7   //done

    kappa_(0.2731, -0.06961e-2, 0.00448e-4, 0.00963e-7, -0.0133e-10), //done

    kappag_(1.46e-3, -0.023e-3, 0.215370e-6, -0.13466e-9, 0.02889e-12),                   // VDIfunc11   // done

    sigma_(0.08233, 1.88316, 0, 0, 0, Tc()),                      // VDIfunc12 // done

    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdiPentC10H20::vdiPentC10H20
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


Foam::vdiPentC10H20::vdiPentC10H20(const dictionary& dict)
:
    vdiPentC10H20()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiPentC10H20::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
