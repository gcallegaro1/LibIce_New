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

#include "vdiNH3.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiNH3, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiNH3,);
    addToRunTimeSelectionTable(liquidProperties, vdiNH3, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiNH3::vdiNH3()
:
    liquidProperties
    (
        17.0305,      // W
        405.6,      //- Critical temperature [K]
        112.8e+5,    //- Critical pressure [Pa]
     
        0.0698,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
     
        195.41,         //- Triple point temperature [K]
        6.177e3,         //- Triple point pressure [Pa] ?     
        239.72,         //- Normal boiling temperature [K]        
        0.0,         //- Dipole moment []
        0.2520,         //- Pitzer's accentric factor []
        2.9217e+04         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    
    
    rho_(3.0590622, 0.05814, 417.510, 0.12280),                         // VDIfunc8 // done
    
    pv_(-6.95697, 0.65477, -1.37769, -3.65958, Tc(), Pc()),               // VDIfunc1 // done
    
    hl_(1831443, 0.31060, 0.010543, -0.044260, 0.114641, Tc()),          // VDIfunc9  // done
    
    Cp_(-7970.50, 156.306, -0.654327, 0.091364e-2, 0.000264e-3),                // VDIfunc2 // done
    
    h_(-7970.50, 156.306, -0.654327, 0.091364e-2, 0.000264e-3, 0),         // VDIfunc13 // done-867.39
    
    Cpg_(1708.0, 1.132, 0.01032, 0.000548e-2, 0.000093e-3),          // VDIfunc3 // done
    
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc
    
    mu_(-16.042, 1161.53, 0.0156130, -0.006786e-3, -0.031577e-6),                  // VDIfunc6 //done
    
    mug_(-0.07883e-5, 0.36749e-7, -0.00451e-10, 0, 0),            // VDIfunc7   //done
    
    kappa_(1.2161, -0.29656e-2, 0.03314e-4, -0.07350e-7, 0.06009e-10), //done
    
    kappag_(-6.68e-3, 0.092e-3, 0.047670e-6, 0, 0),                   // VDIfunc11   // done
    
    sigma_(0.10175, 1.21703, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // done
    
    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdiNH3::vdiNH3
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


Foam::vdiNH3::vdiNH3(const dictionary& dict)
:
    vdiNH3()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiNH3::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
