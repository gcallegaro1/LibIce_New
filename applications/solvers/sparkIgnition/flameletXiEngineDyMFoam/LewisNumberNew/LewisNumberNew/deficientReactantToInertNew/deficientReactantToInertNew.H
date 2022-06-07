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
    Foam::deficientReactantToInertNew

Description
    Lewis number defined by means of the deficient reactant diffusivity 
	with respect to the inert species N2.

\*---------------------------------------------------------------------------*/

#ifndef deficientReactantToInertNew_H
#define deficientReactantToInertNew_H

#include "LewisNumberNew.H"
#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                       Class deficientReactantToInertNew Declaration
\*---------------------------------------------------------------------------*/

class deficientReactantToInertNew
:
    public LewisNumberNew
{

private:

	// Private Data

    	//- Data for diffusivity calculation.

		//- Coefficients of Neufield relation for 
		//	diffusion collision integral calculation.
		dictionary omegaDCoeffs_;
		scalar A_;
		scalar B_;
		scalar C_;
		scalar D_;
		scalar E_;
		scalar F_;
		scalar G_;
		scalar H_;
		
	    Switch limitToStoichiometric_;

        enum Gvariables {GnLess1, Gn};


    	//- Lenard-Jones potentials

		dictionary sigmaDict_;
		scalar sigmaFuel_;
		scalar sigmaN2_;
		scalar sigmaO2_;

		dictionary epsilonKappaDict_;
		scalar epsilonKappaFuel_;
		scalar epsilonKappaN2_;
		scalar epsilonKappaO2_;


    // Private Member Functions

		//- Fuel-N2 diffusivity coefficient calculation
		//	by Wilke and Lee empirical correlation
		scalar DfuelN2
		(
			const scalar& p,
			const scalar& T
		);

		//- O2-N2 diffusivity coefficient calculation
		//	by Wilke and Lee empirical correlation
		scalar DO2N2
		(
			const scalar& p,
			const scalar& T
		);


public:

    //- Runtime type information
    TypeName("deficientReactantToInertNew");


    // Constructors

        //- Construct from components
        deficientReactantToInertNew
		(
    		const dictionary& dict,
    		const dictionary& thermoDict
		);


    //- Destructor
    virtual ~deficientReactantToInertNew();



    // Member Functions

        //- Return the Lewis number
		scalar calcLewisNumber
        (
			const scalar& alpha_,	// fresh mixture thermal diffusivity alpha = kappa/(rho*cp)
			const scalar& p_,
			const scalar& T_,
			const scalar& Tact_,
			const scalar& EqT_,
			const scalar& Tu_,
			const scalar& Eqvr_
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
