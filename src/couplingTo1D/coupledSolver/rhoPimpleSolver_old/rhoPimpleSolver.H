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
    rhoPimpleSolver

SourceFiles
    rhoPimpleSolver.C

\*---------------------------------------------------------------------------*/

#ifndef rhoPimpleSolver_H
#define rhoPimpleSolver_H

#include "fluidThermo.H"
#include "bound.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"
#include "coupledSolver.H"
#include "IOMRFZoneList.H"

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "fluidThermoMomentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "CorrectPhi.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class rhoPimpleSolver Declaration
\*---------------------------------------------------------------------------*/

class rhoPimpleSolver
:
    public coupledSolver
{
    // Private data

        //- Time
        Time runTime_;

        //- Mesh
        fvMesh mesh_;
	
	//- Pimple
	    pimpleControl pimple_;

    	bool adjustTimeStep_; 

    	scalar maxCo_; 

    	scalar maxDeltaT_; 
	
    	//- fvOptions
    	fv::options& fvOptions_; 
	
        autoPtr<fluidThermo> pThermo_;

        //- Thermo
        fluidThermo& thermo_;

        //- Pressure field
        volScalarField& p_;

        //- Density field
        volScalarField rho_;

        //- Velocity field
        volVectorField U_;

        //- Flux field
        surfaceScalarField phi_;
	
	//- pressureControl
	pressureControl pressureControl_;

        //- Turbulence RAS model
        autoPtr<compressible::turbulenceModel> turbulence_;

        volScalarField dpdt_;
	
        volScalarField K_;

        //- Flux field
        volScalarField T_1d_;

        // Cumulative error
        scalar cumulativeContErr_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        rhoPimpleSolver(const rhoPimpleSolver&);

        //- Disallow default bitwise assignment
        void operator=(const rhoPimpleSolver&);


public:

    //- Runtime type information
    TypeName("rhoPimpleSolver");


    // Constructors

        //- Construct from components
        rhoPimpleSolver
        (
            int argc,
            char *argv[],
            const dictionary& dict
        );

    // Destructor

        virtual ~rhoPimpleSolver()
        {}

        // Member Functions
        void setTimeStep(scalar );

        // Edit

        //- Evolve the flow model
        void evolve();

        //- Override boundary values with Riemann problem solution
        void setBoundaryValues(word ,scalar ,scalar ,scalar ,scalar );

        //- Get boundary scalar values for 1D
        scalar getScalarBCValues(const word& ,const word& ) const;

        //- Get boundary vector values for 1D
        scalar getVectorBCValues(const word& ,const word& ) const;

        //- Get time step given CFL
        scalar dtMin(const scalar) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
