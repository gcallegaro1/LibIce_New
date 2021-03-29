/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    Foam::combustionMixture

Description
    combustion mixture

SourceFiles
    combustionMixture.C

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "dictionary.H"
#include "IFstream.H"
#include "OSspecific.H"

#include "thermo.H"
#include "janafThermo.H"
#include "perfectGas.H"
#include "scalarField.H"
#include "Matrix.H"

#include "Switch.H"

#include "thermoPhysicsTypes.H"


#ifndef eqFunctions_H
#define eqFunctions_H

namespace Foam
{

    typedef
    species::thermo
    <
        janafThermo
        <
            perfectGas<specie>
        >,
        sensibleEnthalpy
    > gasThermo;

class eqFunctions
{

private:

    static const scalar eqTempTol_;

    scalar T_;
    scalar p_;

    scalar eqvr_;	// Phi specified by the user
    scalar EGR_;	// EGR specified by the user

	word EGRtype_;	// Type of adopted EGR

	scalarField molPerfectCombustionProducts_;
    scalarField yStart_;

    const gasThermo& O2_;
    const gasThermo& N2_;
    const gasThermo& Ar_;
    const gasThermo& CO2_;
    const gasThermo& H2O_;
    const gasThermo& H_;
    const gasThermo& H2_;
    const gasThermo& N_;
    const gasThermo& NO_;
    const gasThermo& O_;
    const gasThermo& OH_;
    const gasThermo& CO_;
    const gasThermo& Fuel_;

    const scalar& nFuel_; // carbon atoms in fuel
    const scalar& mFuel_; // half of hydrogen atoms in fuel
    const scalar& oFuel_; // oxygen atoms in fuel
    const scalar& niFuel_; // nitrogen atoms in fuel

    scalarField bm_;

    scalarField y_;
    scalarField x_;
    scalarField yad_;			// adiabatic composition
    scalarField yadInertN2_;	// adiabatic composition with N2 inert (without N and NO)

    scalarField yBurn_;

    scalar adiabaticFlameT_;


	// combustive agent molar composition

    scalar xO2_;		// O2 molar fraction
    scalar xN2_;		// N2 molar fraction
    scalar xAr_;		// Ar molar fraction
    scalar xH2O_;		// H2O molar fraction

public:

    enum {O2, N2, Ar, CO2, H2O, H, H2, N, NO, O, OH, CO, fuel};


    // constructor
    eqFunctions
    (
        const scalar& T,
        const scalar& p,
        const scalar& eqvr,
        const scalar& EGR,
		const word& EGRtype,
        const gasThermo& O2prop,
        const gasThermo& N2prop,
        const gasThermo& Arprop,
        const gasThermo& CO2prop,
        const gasThermo& H2Oprop,
        const gasThermo& Hprop,
        const gasThermo& H2prop,
        const gasThermo& Nprop,
        const gasThermo& NOprop,
        const gasThermo& Oprop,
        const gasThermo& OHprop,
        const gasThermo& COprop,
        const gasThermo& Fuelprop,
        const scalar& nFuel,
        const scalar& mFuel,
        const scalar& oFuel,
        const scalar& niFuel,
        const scalar& xO2,
        const scalar& xN2,
        const scalar& xAr,
        const scalar& xH2O
    );

    const scalar& eqvr() const
    {
        return eqvr_;
    }

    scalar& eqvr()
    {
        return eqvr_;
    }

    const scalar& EGR() const
    {
        return EGR_;
    }

    scalar& EGR()
    {
        return EGR_;
    }

    const scalar& T() const
    {
        return T_;
    }

    scalar& T()
    {
        return T_;
    }

    const scalar& p() const
    {
        return p_;
    }

    scalar& p()
    {
        return p_;
    }


//

    const scalarField& yStart() const
    {
        return yStart_;
    }

    scalarField& yStart()
    {
        return yStart_;
    }

//


    void computeEquilibrium();

    void computeRichEquilibrium();

    void computePerfectCombustion();

    void computeAdiabaticFlameTemperature
    (
        const scalar& Tu,
        const scalar& Tb,	// Tb should be equal to the previous time-step adiabaticFlameT to reduce the number of iterations!
        const scalar& yO2,
        const scalar& yN2,
        const scalar& yAr,
        const scalar& yCO2,
        const scalar& yH2O,
        const scalar& yH,
        const scalar& yH2,
        const scalar& yN,
        const scalar& yNO,
        const scalar& yO,
        const scalar& yOH,
        const scalar& yCO,
        const scalar& yFuel,
        const Switch& chemicalEquilibrium
    );

    const scalarField& y() const
    {
        return y_;
    }

    const scalarField& yad() const
    {
        return yad_;
    }

	//- yadInertN2() function, after an adiabatic flame T computation,
	//	calculates the adiabatic composition with the hypothesis
	//	of inert N2 (N and NO are redistributed in N2 and O2).
    const scalarField& yadInertN2();

    const scalarField& x() const
    {
        return x_;
    }

    const scalarField& yBurn() const
    {
        return yBurn_;
    }

    const scalar& adiabaticFlameT() const
    {
        return adiabaticFlameT_;
    }


    void getBurnedGasFractions
    (
        const scalar& c,
        const scalar& yO2P,
        const scalar& yN2,
        const scalar& yAr,
        const scalar& yCO2,
        const scalar& yH2O,
        const scalar& yH,
        const scalar& yH2,
        const scalar& yN,
        const scalar& yNO,
        const scalar& yO,
        const scalar& yOH,
        const scalar& yCO,
        const scalar& yFuelP,

        const scalar& ytO2,
        const scalar& ytN2,
        const scalar& ytAr,
        const scalar& ytCO2,
        const scalar& ytH2O,
        const scalar& ytH,
        const scalar& ytH2,
        const scalar& ytN,
        const scalar& ytNO,
        const scalar& ytO,
        const scalar& ytOH,
        const scalar& ytCO,
        const scalar& ytFuel

    );


};

}// End namespace Foam

#endif
