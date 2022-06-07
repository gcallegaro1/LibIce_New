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
    Foam::HerwegMaly

Description
    1D flame kernel model from Herweg and Maly (SAE 1992).

\*---------------------------------------------------------------------------*/

#ifndef HerwegMaly_H
#define HerwegMaly_H

#include "flameKernelModel.H"
#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                       Class HerwegMaly Declaration
\*---------------------------------------------------------------------------*/

class HerwegMaly
:
    public flameKernelModel
{
private:

	// Private members

        dictionary coeffsDict_;
        
		scalar CTay_;                   //- Taylor length scale coefficient	
		scalar TayLength_;              //- Taylor length scale of turbulence [m] (previously TayIgnition)		
		bool setTayIgnition_;           //- Is the kernel radius greater than Taylor lenght scale? (previously setTIgnition)
		
		scalar laminarStretch_;         //- Laminar flame stretch due to thermo-diffusive instabilities (Markstein)
		scalar turbulentStretch_;       //- Turbulent flame stretch
		bool includeTurbulentStretch_;  //- Do you want to model turbulent stretch effect?
		word turbulentStretchModel_;    //- Which turbulent stretch model?
		scalar AI0Bray_;                //- 1st coefficient of turbulent flame stretch (Bray model)
		scalar BI0Bray_;                //- 2nd coefficient of turbulent flame stretch (Bray model)
		
		bool fullOutput_;               //- Do you want all output to be printed on terminal?

public:

    //- Runtime type information
    TypeName("HerwegMaly");


    // Constructors

        //- Construct from components
        HerwegMaly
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
    virtual ~HerwegMaly();



    // Member Functions
    
        // Access
			
			//- Return the Taylor length scale of turbulence [m]
			const scalar TayLength()
			{
				return TayLength_;
			}

		// Computation

            //- Update Taylor length scale
			void updateTayLength();
			
            //- Check if kernel radius is greater than Taylor length scale
			bool TayIgnitionStart();	
			
			//- Update laminar stretch due to thermo-diffusive instabilities (Markstein)
			void updateLaminarStretch();
			
			//- Update turbulent stretch
			void updateTurbulentStretch();
			
			//- Update turbulent stretch from Bray model
			scalar BrayStretch();
			
			//- Update turbulent stretch from Herweg and Maly model
			scalar HerwegMalyStretch();
			
			//- Update flame kernel radius variation speed
			void updateKernelGrowthRate();					
			
		    //- Evolve the 1D flame kernel model
			void evolve();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
