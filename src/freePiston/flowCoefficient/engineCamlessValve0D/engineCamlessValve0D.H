/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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
    Foam::engineCamlessValve0D

Description

SourceFiles
    engineCamlessValve0DI.H
    engineCamlessValve0D.C
    engineCamlessValve0DIO.C

default values are:

                delta 0.001; // delay time
                //HPistonOpen 0.075;
                HPistonOpen 0.035;
                tInit 0;
                //Ta 4e-3;
                Ta 2e-3;
                tauOn 0.5e-3;
                tauOff 4.5e-3;
                solver RKCK45;
                hInit 0;
                sHOff 0.222;
                sHOn 0.484;
                sLOff 0.592;
                sLOn 0.327;
                A0h 4.52e-6;
                A0l 4.52e-6;
                
                Ph 117.9e5; // in bar
                Pl 1e5; // in bar
                
                rho 856.7;

                Ap 28.274e-6;
                K 26068;
                C 8.9;
	            Fpreload 4; //60;
                m 55.4e-3;
                Vpd 1007.8e-9;
                Eb 1.7052e9;

	            CdL 0.15;
                CdH 0.13;
                       



\*---------------------------------------------------------------------------*/

#ifndef engineCamlessValve0D_H
#define engineCamlessValve0D_H

#include "fvMesh.H"
#include "mathematicalConstants.H"
#include "Function1.H"
#include "freePistonLinearGenerator.H"

#include "IOmanip.H"
#include "ODESystem.H"
#include "ODESolver.H"

#include "OFstream.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class engineCamlessValve0D Declaration
\*---------------------------------------------------------------------------*/

class engineCamlessValve0D
:
    public ODESystem
{
    // Private data

        const freePistonLinearGenerator& engineTime_;

        //- Description of data_
        //autoPtr<Function1<scalar>> valveLift_;
        autoPtr<Function1<scalar>> valveCd_;
        scalar dv_;
        scalar nv_;
        
        // delay parameter
        scalar delta_;

        // initial piston position for valve opening 
        scalar HPistonOpen_;

        // time counter from valve opening time
        scalar tInit_;

        // activation time        
        scalar Ta_;
        
        scalar tauOn_;
        scalar tauOff_;

        // ode solver 
        autoPtr<ODESolver> odeSolver_;
        
        // initial valve lift
        scalar hInit_;
        
        // current valve lift
        scalar hServoValve_;

        scalar hValve_;

        scalar valveVelocity_;

        scalar valveP_;

        // high pressure activation law parameters
        scalar sHOff_;
        scalar sHOn_;

        // low pressure activation law parameters
        scalar sLOff_;
        scalar sLOn_; 

        // actuator parameters

        // orifice areas
	    scalar A0h_;
	    scalar A0l_;

        // high and low oil pressure 
	    scalar Ph_;
	    scalar Pl_; 

        // oil density
	    scalar rho_;

        // piston area
	    scalar Ap_;

        // spring constant
	    scalar K_;

        // damping coefficient
	    scalar C_;

        // preload spring force 
	    scalar Fpreload_;

        // piston mass
	    scalar m_;

        // cylinder dead volume
	    scalar Vpd_;

        // oil bulk modulus
	    scalar Eb_;

        // discharge coefficient
	    scalar CdL_;
        scalar CdH_;       
       
        bool isClosed_;
        bool actuating_;

        //- name of the valve
        word name_;
        //-
        fileName pathFileName_;
        //-
        OFstream valveSummary_;

        OFstream flowAreaSummary_;
        
        //-
        scalar curValveTime_; 
       
        //-
        scalar valveVel_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        engineCamlessValve0D(const engineCamlessValve0D&);

        //- Disallow default bitwise assignment
        void operator=(const engineCamlessValve0D&);

//        scalar adjustCrankAngle(const scalar&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        engineCamlessValve0D(const freePistonLinearGenerator& engineDB, const dictionary& dict);


    // Selectors

    //- Destructor
    ~engineCamlessValve0D();


    // Member Functions

        // return the mass flow rate

        scalar flowRate
        (
            const scalar& pCyl,
            const scalar& tCyl,
            const scalar& kCyl,
            const scalar& RCyl,
            const scalar& pPipe,
            const scalar& tPipe,
            const scalar& kPipe,
            const scalar& RPipe,
            const scalar& theta,
            const word& name
        );

        scalar valveVel()
        {
            return valveVel_;
        }

        //scalarField solve(scalarField yStart, scalarField dyStart, scalar xStart, scalar xEnd, scalar dxEst);
        
        void update();


    	label nEqns() const
    	{
            return 4;
    	}

    	void derivatives 
    	(
        	const scalar x,   
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;

        void jacobian
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

        void derivatives1  
    	(
        	const scalar x,  
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;
        
        void derivatives2 
    	(
        	const scalar x,  
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;

        void derivatives3  
    	(
        	const scalar x,  
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;

        void derivatives4  
    	(
        	const scalar x,  
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;

        void derivatives5  
    	(
        	const scalar x,  
        	const scalarField& y,
        	const label li,
        	scalarField& dydx
    	) const;

    	void jacobian1
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

    	void jacobian2
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

    	void jacobian3
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

    	void jacobian4
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

    	void jacobian5
    	(
        	const scalar x,
        	const scalarField& y,
	        const label li,
        	scalarField& dfdx,
        	scalarSquareMatrix& dfdy
    	) const;

        scalar lowPressureActivationLaw 
        (
	        const scalar hServoValve,
            const scalar sLOn,   
	        const scalar sLOff
        ) const;

        scalar highPressureActivationLaw 
        (
	        const scalar hServoValve,
            const scalar sHOn,   
	        const scalar sHOff
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
