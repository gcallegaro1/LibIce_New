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
    Foam::VDIIC8H18

Description
    iso-Octane

SourceFiles
    VDIIC8H18.C

\*---------------------------------------------------------------------------*/

#ifndef VDIIC8H18_H
#define VDIIC8H18_H

#include "liquidProperties.H"
#include "Yawsfunc1.H"
#include "Yawsfunc2.H"
#include "Yawsfunc3.H"
#include "VDIfunc4.H"
#include "VDIfunc5.H"
#include "Yawsfunc6.H"
#include "Yawsfunc7.H"
#include "Yawsfunc8.H"
#include "Yawsfunc9.H"
#include "Yawsfunc10.H"
#include "Yawsfunc11.H"
#include "Yawsfunc12.H"
#include "APIdiffCoefFunc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class VDIIC8H18 Declaration
\*---------------------------------------------------------------------------*/

class VDIIC8H18
:
    public liquidProperties
{
    // Private data

        Yawsfunc1 pv_;
        Yawsfunc2 Cp_;
        Yawsfunc3 Cpg_;
        VDIfunc4 h_;
        VDIfunc5 B_;
        Yawsfunc6 mu_;
        Yawsfunc7 mug_;
        Yawsfunc8 rho_;
        Yawsfunc9 hl_;
        Yawsfunc10 K_;
        Yawsfunc11 Kg_;
        Yawsfunc12 sigma_;
        APIdiffCoefFunc D_;


public:

    //- Runtime type information
    TypeName("VDIIC8H18");


    // Constructors

        //- Construct null
        VDIIC8H18();

        //- Construct from components
        VDIIC8H18
        (const liquidProperties& l,
            const Yawsfunc8& density,
            const Yawsfunc1& vapourPressure,
            const Yawsfunc9& heatOfVapourisation,
            const Yawsfunc2& heatCapacity,
            const VDIfunc4& enthalpy,
            const Yawsfunc3& idealGasHeatCapacity,
            const VDIfunc5& secondVirialCoeff,
            const Yawsfunc6& dynamicViscosity,
            const Yawsfunc7& vapourDynamicViscosity,
            const Yawsfunc10& thermalConductivity,
            const Yawsfunc11& vapourThermalConductivity,
            const Yawsfunc12& surfaceTension,
            const APIdiffCoefFunc& vapourDiffussivity
        );

        //- Construct from Istream
        VDIIC8H18(Istream& is);

        //- Construct from dictionary
        VDIIC8H18(const dictionary& dict);

        //- Construct copy
        VDIIC8H18(const VDIIC8H18& liq);

        //- Construct and return clone
        virtual autoPtr<liquidProperties> clone() const
        {
            return autoPtr<liquidProperties>(new VDIIC8H18(*this));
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

        //- Liquid thermal conductivity [W/(m K)]
        inline scalar kappa(scalar p, scalar T) const;

        //- Vapour thermal conductivity [W/(m K)]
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
        friend Ostream& operator<<(Ostream& os, const VDIIC8H18& l)
        {
            l.writeData(os);
            return os;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "VDIIC8H18I.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
