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
    engineValveSTL

Description
    Class for manipulating the STL surface of a generic engine valve

SourceFiles
    engineValveSTL.C
    
\*---------------------------------------------------------------------------*/

#ifndef engineValveSTL_H
#define engineValveSTL_H

#include "triSurface.H"
#include "dictionary.H"
#include "graph.H"
#include "Switch.H"
#include "NamedEnum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class engineValveSTL Declaration
\*---------------------------------------------------------------------------*/

class engineValveSTL
{
public:

    // Public data types

        //- Enumeration specifying engine valve type
        enum engineValveType
        {
            evGENERIC,
            evINTAKE,
            evEXHAUST,
            evINJECTOR,
            evINTAKE_CROSSOVER,
            evEXHAUST_CROSSOVER
        };
        
        //- Engine valve type name
        static const NamedEnum<engineValveType, 6>
            engineValveTypeName_;
            
        //- Convert word to engineValveType
        static engineValveType wordToEngineValveType
        (
            const word& type
        );


private:

    // Private Data
    
        //- Valve name
        const word name_;
        
        //- Dictionary including valve information
        const dictionary valveDict_;
        
        //- Valve type
        const engineValveType type_;
        
        //- Valve type name
        const word typeName_;
        
        //- Valve cylinder number
        const label cylNumb_;
        
        //- Coordinate system entries 
        //  (to be written for next mesh deformation)
        
            //- type
            const word coordinateSystemType_;
            
            //- origin
            vector coordinateSystemOrigin_;
            
            //- Coordinate rotation - type
            const word coordinateRotationType_;
            
            //- Coordinate rotation (direction) pointing outward 
            //  with respect to bottom patch position - e3
            vector coordinateRotationE3_;
        
        //- Valve lift profile
        graph liftProfile_;
        
        //- Valve minimum lift [m]
        const scalar minLift_;
        
        //- Distance in the original STL between the valve
        //  and its seat along the valve axis direction [m].
        //  If:
        //  -) Opened valve --> it is positive
        //  -) Closed valve --> it is negative
        const scalar valveToSeatDistance_;
        
        //- Interference at closed valve [m]
        //  between valve and seat diagonal patches
        const scalar closingInterferenceVal_;
        
        //- Engine cycle total duration [CAD]
        const scalar cycleDuration_;
        
        //- STL patches names for valve axis calculation
        
            //- Valve stem patch name
            //  (it must be cylindrical!)
            const word stemSTLPatchName_;
            
            //- Valve bottom patch name
            //  (no matters if it is not flat)
            const word bottomSTLPatchName_;
            
        //- STL patches names for detecting valve position
        //  with respect to its seat
        
            //- Valve diagonal patch name
            //  (it must be conical!)
            const word diagonalSTLPatchName_;
            
            //- Seat diagonal patch name
            //  (it must be conical!)
            const word seatDiagonalSTLPatchName_;
            
        //- Remianing STL patches names
        
            //- Valve top patch name
            //  (everything between stem and diagonal)
            const word topSTLPatchName_;
            
            //- Valve side patch name
            //  (everything between bottom and diagonal)
            const word sideSTLPatchName_;
            
        //- STL patches names composing 
        //  the valve STL surface that
        //  will be rigidely moved
        wordList valveSTLPatchesToMove_;
            
        //- Flags to detect if default entries are modified by the user
        
        Switch readCylNumb_;
        Switch readCoordinateSystemType_;
        Switch readCoordinateSystemOrigin_;
        Switch readCoordinateRotationType_;
        Switch readCoordinateRotationE3_;
        Switch readValveToSeatDistance_;
        Switch readClosingInterferenceVal_;
        Switch readStemSTLPatchName_;
        Switch readBottomSTLPatchName_;
        Switch readDiagonalSTLPatchName_;
        Switch readSeatDiagonalSTLPatchName_;
        Switch readTopSTLPatchName_;
        Switch readSideSTLPatchName_;
        Switch readValveSTLPatchesToMove_;
        
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        engineValveSTL(const engineValveSTL&);

        //- Disallow default bitwise assignment
        void operator=(const engineValveSTL&);
        
        //- Return the valve lift given crank angle in degrees
        scalar lift(const scalar& crankAngle);
        
        //- Calculate the coordinate system origin
        void calcCoordinateSystemOrigin();
        
        //- Calculate the coordinate rotation pointing outward 
        //  with respect to bottom patch position - e3
        void calcCoordinateRotationE3();
        
        //- Calculate the valve-to-seat distance.
        //  Then, update valveToSeatDistance_ value.
        void calcValveToSeatDistance();


public:

    // Constructor

        //- Construct from dictionary
        engineValveSTL
        (
            const word& name,
            const scalar& cycleDuration,
            const dictionary& valveDict,
            const fileName& constantFolderPath
        );


    // Destructor - default


    // Access

        //- Return valve name
        const word& name() const
        {
            return name_;
        }
        
        //- Return dictionary including valve information
        const dictionary& dict() const
        {
            return valveDict_;
        }
        
        //- Return valve type
        const engineValveType& type() const
        {
            return type_;
        }
        
        //- Return valve type name
        const word& typeName() const
        {
            return typeName_;
        }
        
        //- Return the valve cylinder number
        const label& cylNumb() const
        {
            return cylNumb_;
        }
        
        //- Coordinate system entries 
        //  (to be written for next mesh deformation)
        
            //- Return type
            const word& coordinateSystemType() const
            {
                return coordinateSystemType_;
            }
            
            //- Return origin
            const vector& coordinateSystemOrigin() const
            {
                return coordinateSystemOrigin_;
            }
            
            //- Return coordinate rotation - type
            const word& coordinateRotationType() const
            {
                return coordinateRotationType_;
            }
            
            //- Return coordinate rotation vector - e3
            const vector& coordinateRotationE3() const
            {
                return coordinateRotationE3_;
            }
        
        //- Return valve lift profile
        const graph& liftProfile() const
        {
            return liftProfile_;
        }
            
        //- Return valve minimum lift
        const scalar& minLift() const
        {
            return minLift_;
        }
        
        //- Return the engine cycle total duration
        const scalar& cycleDuration() const
        {
            return cycleDuration_;
        }
        
        //- STL patches names for valve axis calculation
        
            //- Return valve stem patch name
            const word& stemSTLPatchName() const
            {
                return stemSTLPatchName_;
            }
            
            //- Return valve bottom patch name
            const word& bottomSTLPatchName() const
            {
                return bottomSTLPatchName_;
            }

        //- STL patches names for detecting valve position
        //  with respect to its seat
        
            //- Return valve diagonal patch name
            const word& diagonalSTLPatchName() const
            {
                return diagonalSTLPatchName_;
            }
            
            //- Return seat diagonal patch name
            const word& seatDiagonalSTLPatchName() const
            {
                return seatDiagonalSTLPatchName_;
            }
      
        //-  Remianing STL patches names
        
            //- Return valve top patch name
            const word& topSTLPatchName() const
            {
                return topSTLPatchName_;
            }
            
            //- Return valve side patch name
            const word& sideSTLPatchName() const
            {
                return sideSTLPatchName_;
            }
            

        //- Return list of patches names composing 
        //  the valve STL surface that will be rigidely moved
        const wordList& valveSTLPatchesToMove() const
        {
            return valveSTLPatchesToMove_;
        }
        
        //- Return if the valve cylinder number
        //  has been read
        const Switch& readCylNumb() const
        {
            return readCylNumb_;
        }


    // Member Functions

        //- Calculate valve relative displacement from minimum lift
        //  position, according to user-specified crank-angle.
        //  -) If lift >= minLift --> valve open
        //  -) If lift < minLift --> valve close
        //
        //  The bool "keepOpen" allows to keep the valve open
        //  (no motion) also when lift < minLift.
        //  The bool "keepClosed" allows to close the valve
        //  also when lift >= minLift.
        //  These are useful to handle small discrepancies between 
        //  the crankAngle at minLift and the "used" crankAngle
        //  at minLift (e.g. rounded value).
        vector relativeDisplacementFromMinLift
        (
            const scalar& crankAngle,
            const bool& keepOpen = false,
            const bool& keepClosed = false
        );
        
        
        //- Calculate valve relative displacement from minimum lift 
        //  to close it.
        //  Default interference value = 0.1 [mm]
        vector relativeDisplacementToClose();
        
        
        //- Calculate valve absolute displacement (from valve seat)
        //  to close it.
        //  Default interference value = 0.1 [mm]
        vector absoluteDisplacementToClose();
        
                
        //- Calculate valve absolute displacement (from valve seat)
        //  to the user-specified minimum lift position
        vector absoluteDisplacementToMinLift();
        
        
        //- Calculate valve absolute displacement (from valve seat)
        //  according to user-specified lift in [m].
        //  The userLift will be applied with respect to
        //  valve seat position; positive values will
        //  open the valve.
        //  For example:
        //  -) userLift = 0 --> valve diagonal overlapped
        //                      to its seat.
        //  -) userLift = minLift --> valve opened to its
        //                            minimum lift.
        //  -) userLift = -1e-4 --> valve closed with an
        //                          interference of -0.1 [mm].
        vector absoluteDisplacement
        (
            const scalar& userLift
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
