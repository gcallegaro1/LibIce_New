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

#include "vdiC5H10.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(vdiC5H10, 0);
    addToRunTimeSelectionTable(liquidProperties, vdiC5H10,);
    addToRunTimeSelectionTable(liquidProperties, vdiC5H10, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::vdiC5H10::vdiC5H10()
:
    liquidProperties
    (
        70.14,      // W
        511.8,      //- Critical temperature [K]
        4.5e+6,    //- Critical pressure [Pa]
     
        0.2579,        //- Critical volume [m^3/kmol]
        0.245,      // approximated    //- Critical compressibility factor []
     
        179.35,         //- Triple point temperature [K]
        7.63e-2,         //- Triple point pressure [Pa] ?     
        322.45,         //- Normal boiling temperature [K]        
        0.0,         //- Dipole moment []
        0.196,         //- Pitzer's accentric factor []
        1.59e+4         //- Solubility parameter [(J/m^3)^0.5] TBD uncertain
    ),
    
    
    rho_(2.8284042, 0.05505, 527.608, 0.09877),                         // VDIfunc8 // done
    
    pv_(-7.40661, 2.43435, -3.92551, 0.49998, Tc(), Pc()),               // VDIfunc1 // done
    
    hl_(554871, 0.36335, -0.005477, 0.004958, -0.001769, Tc()),          // VDIfunc9  // done
    
    Cp_(1669.80, -4.798, 0.020829, -0.001046e-2, 0.0),                // VDIfunc2 // done
    
   // h_(-1.89798546e+02, -1.08099659e-01, 4.73091287e-04, W()),         // VDIfunc4 // 
    h_(1669.80, -4.798, 0.020829, -0.001046e-2, 0.0, -1505.56e3),         // VDIfunc13 // done-867.39
    
    Cpg_(-643.30, 7.233, -0.003724, 0.000694e-3, 0.000447e-3),          // VDIfunc3 // done
    
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc
    
    mu_(-10.885, 923.52, 0.0, 0.0, 0.0),                  // VDIfunc6 //done
    
    mug_(-0.04981e-05, 0.28692e-07, -0.06427e-10, 0.0, 0.0),            // VDIfunc7   //done
    
    kappa_(0.2060, -0.02668e-2, 0.00020e-4, 0.00149e-7, 0.00235e-10), //done
    
    kappag_(-5.09e-3, 0.021e-03, 0.129630e-06, 0.0, 0.0),                   // VDIfunc11   // done
    
    sigma_(0.07418, 1.40256, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // done
    
    D_(147.18, 20.1, 72.15, 28.0)

{}


Foam::vdiC5H10::vdiC5H10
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


Foam::vdiC5H10::vdiC5H10(const dictionary& dict)
:
    vdiC5H10()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::vdiC5H10::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


// ************************************************************************* //
