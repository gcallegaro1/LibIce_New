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

Class
    Foam::vdiPentC10H20

Description
    nHeptane

SourceFiles
    vdiPentC10H20.C

\*---------------------------------------------------------------------------*/

#ifndef vdiPentC10H20_H
#define vdiPentC10H20_H

#include "liquidProperties.H"
#include "Yawsfunc1.H"
#include "Yawsfunc2.H"
#include "Yawsfunc3.H"
#include "Yawsfunc6.H"
#include "Yawsfunc7.H"
#include "Yawsfunc8.H"
#include "Yawsfunc9.H"
#include "Yawsfunc10.H"
#include "Yawsfunc11.H"
#include "Yawsfunc12.H"
#include "VDIfunc1.H"
#include "VDIfunc2.H"
#include "VDIfunc3.H"
#include "VDIfunc4.H"
#include "VDIfunc5.H"
#include "VDIfunc6.H"
#include "VDIfunc7.H"
#include "VDIfunc8.H"
#include "VDIfunc9.H"
#include "VDIfunc10.H"
#include "VDIfunc11.H"
#include "VDIfunc12.H"
#include "VDIfunc13.H"

#include "NSRDS0ThermophysicalFunction.H"
#include "NSRDS1ThermophysicalFunction.H"
#include "NSRDS2ThermophysicalFunction.H"
#include "NSRDS3ThermophysicalFunction.H"
#include "NSRDS4ThermophysicalFunction.H"
#include "NSRDS5ThermophysicalFunction.H"
#include "NSRDS6ThermophysicalFunction.H"
#include "NSRDS7ThermophysicalFunction.H"
#include "NSRDS14ThermophysicalFunction.H"
#include "APIdiffCoefThermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class vdiPentC10H20 Declaration
\*---------------------------------------------------------------------------*/

class vdiPentC10H20
:
    public liquidProperties
{
    // Private Data

        thermophysicalFunctions::VDIfunc8 rho_;
        thermophysicalFunctions::VDIfunc1 pv_;
        thermophysicalFunctions::VDIfunc9 hl_;
        thermophysicalFunctions::VDIfunc2 Cp_;
        //thermophysicalFunctions::VDIfunc4 h_;
        thermophysicalFunctions::VDIfunc13 h_;
        thermophysicalFunctions::VDIfunc3 Cpg_;
        thermophysicalFunctions::VDIfunc5 B_;
        thermophysicalFunctions::VDIfunc6 mu_;
        thermophysicalFunctions::VDIfunc7 mug_;
        thermophysicalFunctions::VDIfunc10 kappa_;
        thermophysicalFunctions::VDIfunc11 kappag_;
        thermophysicalFunctions::VDIfunc12 sigma_;
        thermophysicalFunctions::APIdiffCoef D_;


public:

    friend class liquidProperties;

    //- Runtime type information
    TypeName("vdiPentC10H20");


    // Constructors

        //- Construct null
        vdiPentC10H20();

        //- Construct from components
        vdiPentC10H20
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
        );

        //- Construct from dictionary
        vdiPentC10H20(const dictionary& dict);

        //- Construct and return clone
        virtual autoPtr<liquidProperties> clone() const
        {
            return autoPtr<liquidProperties>(new vdiPentC10H20(*this));
        }


    // Member Functions

        //- Liquid density [kg/m^3]
        inline scalar rho(scalar p, scalar T) const;

        //- Vapour pressure [Pa]
        inline scalar pv(scalar p, scalar T) const;

        //- Heat of vapourisation [J/kg]
        inline scalar hl(scalar p, scalar T) const;

        //- Liquid heat capacity [J/kg/K]
        inline scalar Cp(scalar p, scalar T) const;

        //- Liquid enthalpy [J/kg]
        inline scalar h(scalar p, scalar T) const;

        //- Ideal gas heat capacity [J/kg/K]
        inline scalar Cpg(scalar p, scalar T) const;

        //- Second Virial Coefficient [m^3/kg]
        inline scalar B(scalar p, scalar T) const;

        //- Liquid viscosity [Pa s]
        inline scalar mu(scalar p, scalar T) const;

        //- Vapour viscosity [Pa s]
        inline scalar mug(scalar p, scalar T) const;

        //- Liquid thermal conductivity  [W/m/K]
        inline scalar kappa(scalar p, scalar T) const;

        //- Vapour thermal conductivity  [W/m/K]
        inline scalar kappag(scalar p, scalar T) const;

        //- Surface tension [N/m]
        inline scalar sigma(scalar p, scalar T) const;

        //- Vapour diffusivity [m^2/s]
        inline scalar D(scalar p, scalar T) const;

        //- Vapour diffusivity [m^2/s] with specified binary pair
        inline scalar D(scalar p, scalar T, scalar Wb) const;


    // I-O

        //- Write the function coefficients
        void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "vdiPentC10H20I.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
