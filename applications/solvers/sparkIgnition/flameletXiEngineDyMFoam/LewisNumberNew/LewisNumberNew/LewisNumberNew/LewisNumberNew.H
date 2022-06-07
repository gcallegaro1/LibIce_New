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
    Foam::LewisNumberNew


Description
    The Lewis number is used to describe the difference between thermal and 
	species diffusivities and affects the flame stretch.

\*---------------------------------------------------------------------------*/

#ifndef LewisNumberNew_H
#define LewisNumberNew_H

#include "PtrList.H"
#include "IOdictionary.H"
#include "volFieldsFwd.H"
#include "autoPtr.H"
#include "activationTemperature.H"
#include "thermoPhysicsTypes.H"
#include "LeFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class LewisNumberNew Declaration
\*---------------------------------------------------------------------------*/

class LewisNumberNew
{

protected:

    // Protected data

        const dictionary& dict_;	
        const dictionary& thermoDict_;	

		dictionary LewisNumbDict_;
		word fuelType_;					// Type of used fuel
    	scalar n_;						// Abundant reactant order of reaction
    	scalar m_;						// Deficient reactant order of reaction


       // Thermodynamic Properties

		scalar fuelMolWeight_;
		scalar O2MolWeight_;
		scalar N2MolWeight_;


		// Lewis number

		scalar Le_;


public:

    //-Runtime type information
    TypeName("LewisNumberNew");

    // Declare runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            LewisNumberNew,
            dictionary,
            (
    			const dictionary& dict,
    			const dictionary& thermoDict
            ),
            (dict, thermoDict)
        );


    // Constructors

        //- Construct from components
        LewisNumberNew
		(
    		const dictionary& dict,
    		const dictionary& thermoDict			
		);


    //- Destructor
    virtual ~LewisNumberNew();


    // Selector

        static autoPtr<LewisNumberNew> New
        (
    		const dictionary& dict,
    		const dictionary& thermoDict
        );


    // Member Functions

        //- Return the Lewis number
		virtual scalar calcLewisNumber
        (
			const scalar& alpha_, 	// fresh mixture thermal diffusivity alpha = kappa/(rho*cp)
			const scalar& p_,
			const scalar& T_,
			const scalar& Tact_,
			const scalar& EqT_,
			const scalar& Tu_,
			const scalar& Eqvr_
        ) = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
