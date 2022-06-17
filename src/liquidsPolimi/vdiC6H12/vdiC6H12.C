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

#include "vdiC6H12.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiC6H12, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiC6H12,);
    addToRunTimeSelectionTable(liquidProperties, vdiC6H12, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiC6H12::vdiC6H12()
:
    liquidProperties
    (
        84.16,      // W
        504.1,      //- Critical temperature [K]
        3.14e+6,    //- Critical pressure [Pa]
     
        0.3551,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
     
        133.15,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ?     
        337.0,         //- Normal boiling temperature [K]        
        0.0,         //- Dipole moment []
        0.280,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    rho_(0.8801299, 0.03133, 527.799, 0.10495),                         // VDIfunc8 // done
    
    pv_(-7.33957, 1.34870, -2.99451, -2.94896, Tc(), Pc()),               // VDIfunc1 // done
    
    hl_(513725, 0.37872, -0.000197, 0.001530, -0.001383, Tc()),          // VDIfunc9  // done
    
    Cp_(2295.40, -6.879, 0.028938, -0.002408e-2, 0.0),                // VDIfunc2 // done
    
   // h_(-1.89798546e+02, -1.08099659e-01, 4.73091287e-04, W()),         // VDIfunc4 // 
    h_(2295.40, -6.879, 0.028938, -0.002408e-2, 0.0, -867.39e3),         // VDIfunc13 // done-867.39
    
    Cpg_(-87.10, 6.588, -0.003814, 0.000843e-3, 0.003359e-3),          // VDIfunc3 // done
    
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc
    
    mu_(-10.489, 740.98, 0.000692, -0.000845e-3, 0.0),                  // VDIfunc6 //done
    
    mug_(-0.06612e-05, 0.26302e-07, -0.07209e-10, 0.0, 0.0),            // VDIfunc7   //done
    
    kappa_(0.2227, -0.03417e-2, 0.00015e-4, 0.00069e-7, -0.00101e-10), //done
    
    kappag_(-8.88e-3, 0.052e-03, 0.070750e-06, 0.0, 0.0),                   // VDIfunc11   // done
    
    sigma_(0.05216, 1.19509, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // done
    
    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdiC6H12::vdiC6H12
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


Foam::vdiC6H12::vdiC6H12(const dictionary& dict)
:
    vdiC6H12()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiC6H12::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
