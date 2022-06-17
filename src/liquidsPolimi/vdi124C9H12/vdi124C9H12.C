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

#include "vdi124C9H12.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdi124C9H12, 0);
    addToRunTimeSelectionTable(liquidProperties, vdi124C9H12,);
    addToRunTimeSelectionTable(liquidProperties, vdi124C9H12, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdi124C9H12::vdi124C9H12()
:
    liquidProperties
    (
        120.20,      // W
        649.0,
        3.23e+6,    //- Critical pressure [Pa]
     
        0.42904,        //- Critical volume [m^3/kmol]
     
        0.245,      // approximated    //- Critical compressibility factor []
     
        212.15,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ? 
     
        442.4 ,         //- Normal boiling temperature [K]        
        0.0,         //- Dipole moment []
        0.378,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    rho_(0.5906505, 0.02357, 684.742, 0.09503),                         // VDIfunc8 // done
    
    pv_(-7.83665, 1.33982, -3.33017, -2.27109, Tc(), Pc()),               // VDIfunc1 // done
    
    hl_(493080, 0.35795, -0.003094, 0.005377, -0.003509, Tc()),          // VDIfunc9  // done
    
    Cp_(919.40, 2.943, 0.0, 0.0, 0.0),                // VDIfunc2 // done
    
   // h_(-1.89798546e+02, -1.08099659e-01, 4.73091287e-04, W()),         // VDIfunc4 // 
    h_(919.40, 2.943, 0.0, 0.0, 0.0, -514.98e3),         // VDIfunc13 // done-867.39
    
    Cpg_(31.00, 4.930, -0.002288, 0.000352e-3, 0.000476e-3),          // VDIfunc3 // done
    
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc
    
    mu_(-11.643, 1374.16, 0.0, 0.0, 0.0),                  // VDIfunc6 //done
    
    mug_(-0.06620e-05, 0.23995e-07, -0.05812e-10, 0.0, 0.0),            // VDIfunc7   //done
    
    kappa_(0.1917, -0.02076e-2, 0.00001e-4, 0.00022e-7, -0.00033e-10), //done
    
    kappag_(-9.64e-3, 0.056e-03, 0.029870e-06, 0.0, 0.0),                   // VDIfunc11   // done
    
    sigma_(0.06319, 1.25600, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // done
    
    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdi124C9H12::vdi124C9H12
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


Foam::vdi124C9H12::vdi124C9H12(const dictionary& dict)
:
    vdi124C9H12()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdi124C9H12::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
