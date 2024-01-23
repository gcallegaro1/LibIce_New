/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2019 OpenFOAM Foundation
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
    Foam::freePistonLinearGenerator

Description
    In case of free pistons, the piston position is determined by a user-defined
    position according to time.

    The piston trajectory is specified in \c constant/engineGeometry using a
    table or a separated file. The position is relative to the cylinder head,
    i.e. decreasing when compressing.

    For example,
    \verbatim
        pistonPositionTime  table ( (0 0.13) (0.020 0.03) );
    \endverbatim

    or with a tableFile
    \verbatim
        pistonPositionTime  tableFile;
        pistonPositionTimeCoeffs
        {
            file                "data";
            outOfBounds         clamp;
            interpolationScheme linear;
        }
    \endverbatim

SourceFiles
    freePistonLinearGenerator.C

\*---------------------------------------------------------------------------*/

#ifndef freePistonLinearGenerator_H
#define freePistonLinearGenerator_H

#include "engineTime.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "Function1.H"

//#include "LEMGeneratorModel.H"
#include "linearGeneratorModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class freePistonLinearGenerator Declaration
\*---------------------------------------------------------------------------*/

class freePistonLinearGenerator
:
    public engineTime
{
    // Private Data

        dimensionedScalar bore_;

        autoPtr<Function1<scalar>> pistonPositionTime_;
        
        // multiplier of piston surface
        scalar cGasSpring_; 

        // multiplier of piston surface
        scalar cVolGasSpring_; 
                
        // mass of the piston
        scalar pistonMass_;
        
        // initial gas spring pressure (with engine piston at "assumed BDC")
        scalar p0Gas_;
        
        // cp/cv ratio of the gas spring
        scalar kGasSpring_;
        
        // reference gas spring volume at simulation startTime
        scalar V0GasSpring_;

        // current gas spring volume
        mutable scalar VGasSpring_;

        // reference to piston velocity
        mutable scalar pistonVel_;
        
        // actual piston position
        mutable scalar actualPistonPosition_;
        
        // old piston position
        mutable scalar oldPistonPosition_;
                
        // friction coefficient
        scalar Cf_;
        
        // generator equivalent friction coefficient
        //scalar Cgf_;
        autoPtr<linearGeneratorModel> linearGenerator_;       
        
        // generator equivalent friction coefficient
        //scalar Cgf0_;

        // gas spring pressure
        mutable scalar pGasSpring_;
	
	//Electric Force
	mutable scalar Fel_;

	//Output Current
	mutable scalar i_;

	//Output Voltage of the phase A;
	mutable scalar e1_;
	
	//Output Voltage of the phase B;
	mutable scalar e2_;
	
	//Output Voltage of the phase C;
	mutable scalar e3_;
	
	//Output instant power;
	mutable scalar p_;
        


public:

    //- Runtime type information
    TypeName("freePistonLinearGenerator");


    // Constructors

        //- Construct from objectRegistry arguments
        freePistonLinearGenerator
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "engineGeometry"
        );

        //- Disallow default bitwise copy construction
        freePistonLinearGenerator(const freePistonLinearGenerator&) = delete;


    //- Destructor
    virtual ~freePistonLinearGenerator()
    {}


    // Member Functions

        // Conversion

            //- Calculate the piston position from the engine geometry
            //  and given time.
            scalar pistonPosition(const scalar t) const;

            //- Calculate the piston position from the engine geometry
            //  and given crank angle.
            scalar piston1Position(const scalar t) const;

            //- Calculate the piston position from the engine geometry
            //  and given crank angle.
            scalar piston2Position(const scalar t) const;


        // Access

            //- Return the engines bore
            const dimensionedScalar& bore() const
            {
                return bore_;
            }

            //- Return current engine time
            virtual scalar theta() const;

            //- Return time unit
            virtual word unit() const;

            //- Return engine time increment
            virtual scalar deltaTheta() const;

            const dimensionedScalar& rpm() const
            {
                return GREAT;
            }

            // multiplier of piston surface
            scalar cGasSpring() const
            {
                return cGasSpring_;
            } 
            
            // mass of the piston
            scalar pistonMass() const
            {
                return pistonMass_;
            } 
        
            // initial gas spring pressure (with engine piston at "assumed BDC")
            scalar p0Gas() const
            {
                return p0Gas_;
            } 
        
            // reference to initial gas spring pressure (with engine piston at "assumed BDC")
            scalar& p0Gas() 
            {
                return p0Gas_;
            } 

            // initial gas spring pressure (with engine piston at "assumed BDC")
            scalar pGasSpring() const
            {
                return pGasSpring_;
            } 
        
            // cp/cv ratio of the gas spring
            scalar kGasSpring() const
            {
                return kGasSpring_; 
            }
            
            // reference gas spring volume at simulation startTime
            scalar V0GasSpring() const
            {
                return V0GasSpring_;
            }
            
            // current gas spring volume
            scalar VGasSpring() const
            {
                return VGasSpring_;
            }
            
            // actual piston position
            scalar actualPistonPosition() const
            {
                return actualPistonPosition_;
            }
            
            // old piston position
            scalar oldPistonPosition() const
            {
                return oldPistonPosition_;            
            }
            
               // piston Velocity
            scalar pistonVel() const
            {
                return pistonVel_;            
            }

	        // Electric Force
	        scalar Felectric() const
            {
                return Fel_;            
            }

	        // Output Current
	        scalar I() const
            {
                return i_;            
            }

	        // Output Voltage 
	        scalar V1() const
            {
                return e1_;            
            }
            
            // Output Voltage 
    	    scalar V2() const
            {
                return e2_;            
            }
            
            // Output Voltage 
    	    scalar V3() const
            {
                return e3_;            
            }
            
            // Output instant power
    	    scalar Power() const
            {
                return p_;            
            }
            
            scalar pistonHeadDistance() const;
            
            void setGasSpringVolume(); 
            
            //void setElectricLoad();

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const freePistonLinearGenerator&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
