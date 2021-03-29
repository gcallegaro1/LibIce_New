/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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
    Foam::volvoDiesel

Description
    nDodecane

SourceFiles
    volvoDiesel.C

\*---------------------------------------------------------------------------*/

#ifndef volvoDiesel_H
#define volvoDiesel_H

#include "liquidProperties.H"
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
#include "APIdiffCoefFunc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class volvoDiesel Declaration
\*---------------------------------------------------------------------------*/

class volvoDiesel
:
    public liquidProperties
{
    // Private data

        VDIfunc1 pv_;
        VDIfunc2 Cp_;
        VDIfunc3 Cpg_;
        VDIfunc4 h_;
        VDIfunc5 B_;
        VDIfunc6 mu_;
        VDIfunc7 mug_;
        VDIfunc8 rho_;
        VDIfunc9 hl_;
        VDIfunc10 K_;
        VDIfunc11 Kg_;
        VDIfunc12 sigma_;
        APIdiffCoefFunc D_;


public:

    //- Runtime type information
    TypeName("volvoDiesel");


    // Constructors

        //- Construct null
        volvoDiesel();

        //- Construct from conponents
        volvoDiesel
        (
            const liquidProperties& l,
            const VDIfunc8& density,
            const VDIfunc1& vapourPressure,
            const VDIfunc9& heatOfVapourisation,
            const VDIfunc2& heatCapacity,
            const VDIfunc4& enthalpy,
            const VDIfunc3& idealGasHeatCapacity,
            const VDIfunc5& secondVirialCoeff,
            const VDIfunc6& dynamicViscosity,
            const VDIfunc7& vapourDynamicViscosity,
            const VDIfunc10& thermalConductivity,
            const VDIfunc11& vapourThermalConductivity,
            const VDIfunc12& surfaceTension,
            const APIdiffCoefFunc& vapourDiffussivity
        );

        //- Construct from Istream
        volvoDiesel(Istream& is);

        //- Construct from dictionary
        volvoDiesel(const dictionary& dict);

        //- Construct copy
        volvoDiesel(const volvoDiesel& liq);

        //- Construct and return clone
        virtual autoPtr<liquidProperties> clone() const
        {
            return autoPtr<liquidProperties>(new volvoDiesel(*this));
        }


    // Member Functions

        //- Liquid density [kg/m^3]
        inline scalar rho(scalar p, scalar T) const;

        //- Vapour pressure [Pa]
        inline scalar pv(scalar p, scalar T) const;

        //- Heat of vapourisation [J/kg]
        inline scalar hl(scalar p, scalar T) const;

        //- Liquid heat capacity [J/(kg K)]
        inline scalar Cp(scalar p, scalar T) const;

        //- Liquid Enthalpy [J/(kg)]
        inline scalar h(scalar p, scalar T) const;

        //- Ideal gas heat capacity [J/(kg K)]
        inline scalar Cpg(scalar p, scalar T) const;

        //- Second Virial Coefficient [m^3/kg]
        inline scalar B(scalar p, scalar T) const;

        //- Liquid viscosity [Pa s]
        inline scalar mu(scalar p, scalar T) const;

        //- Vapour viscosity [Pa s]
        inline scalar mug(scalar p, scalar T) const;

        //- Liquid thermal conductivity  [W/(m K)]
        inline scalar kappa(scalar p, scalar T) const;

        //- Vapour thermal conductivity  [W/(m K)]
        inline scalar kappag(scalar p, scalar T) const;

        //- Surface tension [N/m]
        inline scalar sigma(scalar p, scalar T) const;

        //- Vapour diffussivity [m2/s]
        inline scalar D(scalar p, scalar T) const;

        //- Vapour diffussivity [m2/s] with specified binary pair
        inline scalar D(scalar p, scalar T, scalar Wb) const;


    // I-O

        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            liquidProperties::writeData(os); os << nl;
            rho_.writeData(os); os << nl;
            pv_.writeData(os); os << nl;
            hl_.writeData(os); os << nl;
            Cp_.writeData(os); os << nl;
            Cpg_.writeData(os); os << nl;
            B_.writeData(os); os << nl;
            mu_.writeData(os); os << nl;
            mug_.writeData(os); os << nl;
            K_.writeData(os); os << nl;
            Kg_.writeData(os); os << nl;
            sigma_.writeData(os); os << nl;
            D_.writeData(os); os << endl;
        }

        //- Ostream Operator
        friend Ostream& operator<<(Ostream& os, const volvoDiesel& l)
        {
            l.writeData(os);
            return os;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "volvoDieselI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
