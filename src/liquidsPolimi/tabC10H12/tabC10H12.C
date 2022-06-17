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

#include "tabC10H12.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(tabC10H12, 0);
    addToRunTimeSelectionTable(liquidProperties, tabC10H12,);
    addToRunTimeSelectionTable(liquidProperties, tabC10H12, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tabC10H12::tabC10H12()
:
    liquidProperties
    (
        132,      // W
        720.15,      //- Critical temperature [K]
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
    rho_(2.91033, 0.05868, 486.25, 0.12037),                         // VDIfunc8 // done
    pv_(-7.27889, 1.48754, -2.87593, -2.22146, Tc(), Pc()),               // VDIfunc1 // Qiyan
  //  pv_(-8.6594, 1.17168, -4.82909, -7.1107, Tc(), Pc()),               // VDIfunc1 // 
    hl_(542162, 0.38763, -0.001198, 0.000349, 0.000286, Tc()),          // VDIfunc9  // Qiyan 
   // hl_(463304, 0.41354, -0.009892, 0.000349, 0.000286, Tc()),          // VDIfunc9  // 
    
    Cp_(2205.50, -3.759, 0.013845, -0.000008e-2, 0.0),                // VDIfunc2 //
    h_(-1.89798546e+02, -1.08099659e-01, 4.73091287e-04, W()),         // VDIfunc4 // 
    Cpg_(-15.8, 6.569, -0.003255, 0.000607e-3, 0.000732e-3),          // VDIfunc3 // 
    B_(Tc(), Pc(), omega(), W()*1e-03),                                 // VDIfunc
    mu_(-15.989, 1195.02, 0.016021, -0.007038e-3, -0.020987e-6),                  // VDIfunc6 // 
    mug_(-0.01656e-05, 0.24855e-07, -0.03565e-10, 0.0, 0.0),            // VDIfunc7   // 
    kappa_(0.2529, -0.05640e-2, 0.00284e-4, 0.00123e-7, -0.00089e-10),
    kappag_(-3.27e-3, 0.032e-03, 0.09904e-06, 0.0, 0.0),                   // VDIfunc11   //
    //kappag_(-3.27e-3, 0.032e-03, 0.0994e-06, 0.0, 0.0),                   // VDIfunc11   // 
    sigma_(0.05202, 1.20435, 0.0, 0.0, 0.0, Tc()),                      // VDIfunc12 // 
    D_(147.18, 20.1, 72.15, 28.0)   
    {
    
}


Foam::tabC10H12::tabC10H12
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



Foam::tabC10H12::tabC10H12(const dictionary& dict)
:
    tabC10H12()
{
    readIfPresent(*this, dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::tabC10H12::write(Ostream& os) const
{
    liquidProperties::write(*this, os);
}


Foam::scalar Foam::tabC10H12::getTabulatedValue(const List<scalar>& TList, const List<scalar>& PropertiesList, scalar T) const
{
    if(T > TList[TList.size()-1])
    {
        return PropertiesList[TList.size()-1];
    }
    else if(T <= TList[0])
    {
        return PropertiesList[0];
    }
    else
    {
        for(scalar i = 0; i < TList.size() - 1; i++)
        {
            if(T > TList[i] && T <= TList[i+1])
            {
                return (T - TList[i]) / max(TList[i+1] - TList[i], SMALL) * (PropertiesList[i+1] - PropertiesList[i]) + PropertiesList[i];
            }
        }
    }
    
}
// ************************************************************************* //
