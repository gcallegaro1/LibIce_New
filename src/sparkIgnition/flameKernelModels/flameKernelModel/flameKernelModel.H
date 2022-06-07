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
    Foam::flameKernelModel


Description
    Abstract class for 1D flame kernel modelling.

\*---------------------------------------------------------------------------*/

#ifndef flameKernelModel_H
#define flameKernelModel_H

#include "fvCFD.H"
#include "PtrList.H"
#include "IOdictionary.H"
#include "volFieldsFwd.H"
#include "autoPtr.H"

#include "ignitionSite.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class flameKernelModel Declaration
\*---------------------------------------------------------------------------*/

class flameKernelModel
{

protected:

    // Protected data

        const Time& runTime_;
        
        const dictionary& dict_;	
		const ignitionSite& ignSite_;           //- Ignition site features		
		label nSubCycles_;                      //- N. of sub-iterations
		scalar tIgnition_;                      //- Ignition time

				
		scalar flameRadius_;                    //- Flame kernel radius [m]
		scalar flameRadiusOld_;                 //- Previous time-step flame kernel radius [m]
		scalar drdt_;                           //- Flame kernel radius variation speed [m/s]
		scalar drdtSub_;                        //- Flame kernel radius variation speed during sub-cycles [m/s]

        const scalar& deltaLTherm_;             //- Thermal laminar flame thickness [m]
        const scalar& Mac_;                     //- Markstein number
                
        const scalar& uprime_; 			        //- Turbulence intensity [m/s]
        const scalar& k_; 			            //- Turbulent kinetic energy [m2/s2]
        const scalar& epsilon_; 			    //- Turbulent kinetic energy dissipation rate [m2/s3]
        const scalar& lTurb_; 		            //- Integral length scale of turbulence [m]              
        const scalar& muu_;			            //- Dynamic viscosity of unburned mixture [kg/m/s]
        const scalar& rhou_;			        //- Unburned mixture density [kg/m3]   
        const scalar& rhob_;			        //- Burned mixture density [kg/m3]       
        const scalar& Tu_;			            //- Unburned mixture temperature [K]
        const scalar& Tb_;			            //- Burned mixture temperature [K]
        
        const vector& flameKernelU_; 		    //- Flame kernel velocity due to interaction with surrounding flow [m/s]
        
        const scalar& Su_;				        //- Unstrained laminar flame speed [m/s]
        const scalar& XiEqStar_;			    //- Fully-turbulent flame wrinkle
        

public:

    //-Runtime type information
    TypeName("flameKernelModel");

    // Declare runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            flameKernelModel,
            dictionary,
            (
                const Time& runTime,
                const dictionary& dict,
                const ignitionSite& ignSite,
                const scalar& deltaLTherm,
                const scalar& Mac,
                const scalar& uprime,
                const scalar& k,
                const scalar& epsilon,
                const scalar& lTurb,
                const scalar& muu,
                const scalar& rhou,
                const scalar& rhob,
                const scalar& Tu,
                const scalar& Tb,
                const vector& flameKernelU,
                const scalar& Su,
                const scalar& XiEqStar
            ),
            (runTime, dict, ignSite, deltaLTherm, Mac, uprime, k, epsilon, lTurb, muu, rhou, rhob, Tu, Tb, flameKernelU, Su, XiEqStar)
        );


    // Constructors

        //- Construct from components
        flameKernelModel
		(
		    const Time& runTime,
        	const dictionary& dict,
            const ignitionSite& ignSite,
            const scalar& deltaLTherm,
            const scalar& Mac,
            const scalar& uprime,
            const scalar& k,
            const scalar& epsilon,
            const scalar& lTurb,
            const scalar& muu,
            const scalar& rhou,
            const scalar& rhob,
            const scalar& Tu,
            const scalar& Tb,
            const vector& flameKernelU,
            const scalar& Su,
            const scalar& XiEqStar
		);


    //- Destructor
    virtual ~flameKernelModel();


    // Selector

        static autoPtr<flameKernelModel> New
        (
            const Time& runTime,
        	const dictionary& dict,
            const ignitionSite& ignSite,
            const scalar& deltaLTherm,
            const scalar& Mac,
            const scalar& uprime,
            const scalar& k,
            const scalar& epsilon,
            const scalar& lTurb,
            const scalar& muu,
            const scalar& rhou,
            const scalar& rhob,
            const scalar& Tu,
            const scalar& Tb,
            const vector& flameKernelU,
            const scalar& Su,
            const scalar& XiEqStar
        );


    // Member Functions

		// Access
			
			//- Return the flame kernel radius [m]
			const scalar flameRadius()
			{
				return flameRadius_;
			}
			
			//- Return the flame kernel radius variation speed [m/s]
			const scalar drdt()
			{
				return drdt_;
			}

		// Computation

		    //- Evolve the 1D flame kernel model
			virtual void evolve() = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
