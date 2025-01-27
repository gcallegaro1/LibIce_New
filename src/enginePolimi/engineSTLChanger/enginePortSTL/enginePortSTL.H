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
    enginePortSTL

Description
    Class for manipulating the STL surface of an engine port that can be:
    -) attached to the liner and:
        a) moved (also partially) with a user-defined profile
           along a user-defined direction ("linerGeneric");
        b) static ("linerStatic");
        c) moved (also partially) as the piston ("linerPistonMotion");
    -) attached to the piston, hence moved with it (e.g. crevice) 
       ("pistonCrevice");
    -) attached to the cylinder head, hence static 
       ("cylinderHeadStatic").

SourceFiles
    enginePortSTL.C
    
\*---------------------------------------------------------------------------*/

#ifndef enginePortSTL_H
#define enginePortSTL_H

#include "triSurface.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "engineTime.H"
#include "graph.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class enginePortSTL Declaration
\*---------------------------------------------------------------------------*/

class enginePortSTL
{
public:

    // Public data types

        //- Enumeration specifying enginePort type
        enum enginePortType
        {
            epLINER_GENERIC,
            epLINER_STATIC,
            epLINER_PISTON_MOTION,
            epPISTON_CREVICE,
            epCYLHEAD_STATIC
        };
        
        //- Port type name
        static const NamedEnum<enginePortType, 5>
            enginePortTypeName_;
            
        //- Convert word to enginePortType
        static enginePortType wordToEnginePortType
        (
            const word& type
        );


private:

    // Private Data

        //- Port name
        const word name_;
        
        //- Dictionary including port information
        const dictionary portDict_;
        
        //- Port type
        const enginePortType type_;
        
        //- Port type name
        const word typeName_;
        
        //- Port of cylinder number
        const label cylNumb_;
        
        //- Engine time pointer
        autoPtr<engineTime> runTimePtr_;
        
        //- Engine cycle total duration [CAD]
        const scalar cycleDuration_;
        
        //- Coordinate system entries 
        //  (to be written for next mesh deformation)
        
            //- type
            const word coordinateSystemType_;
            
            //- origin
            vector coordinateSystemOrigin_;
            
            //- Coordinate rotation - type
            const word coordinateRotationType_;
            
            //- Coordinate rotation (direction) - e3
            //  It must be equal to cylinder axis,
            //  pointing towards the cylinder head (TDC).
            //  Default value - Z axis direction.
            vector coordinateRotationE3_;
        
        //- User-defined port motion profile.
        graph portMotionProfile_;
            
        //- STL patches names composing 
        //  the port STL surface that
        //  will be rigidely moved
        wordList portSTLPatchesToMove_;
        
        //- List of engine phases where the ports
        //  baffles are active.
        wordList portActiveEnginePhases_;
        
        //- Mesh generation information
        
            //- Flag to avoid mesh
            //  generation and simulation
            //  inside a port, when not active.
            //  Default: 'true'.
            bool meshPortClosed_;
            
            //- Flag to specify if an STL
            //  geometry is needed for the
            //  mesh generation.
            //  Default: 'true'.
            bool useSTLForMesh_;
            
            //- Flag to specify if mesh
            //  generation should involve
            //  the usage of 'snappyHexMesh'
            //  utility.
            //  Default: 'true'.
            bool useSnappyHexMeshForMesh_;
            
        //- Flags to detect if default entries are modified by the user
        
        Switch readCylNumb_;
        Switch readCoordinateSystemType_;
        Switch readCoordinateSystemOrigin_;
        Switch readCoordinateRotationType_;
        Switch readCoordinateRotationE3_;
        Switch readPortSTLPatchesToMove_;
        Switch readPortActiveEnginePhases_;
        
        //- Time-step for TDC and BDC position calculation [CAD]
        //  Needed especially in case of pin-offset.
        const scalar deltaThetaMin_;
        
        //- Crank-angle value with piston at TDC [CAD]
        //  Needed especially in case of pin-offset.
        scalar thetaAtMinDisplacement_;
        
        //- Crank-angle value with piston at BDC [CAD]
        //  Needed especially in case of pin-offset.
        scalar thetaAtMaxDisplacement_;
        
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        enginePortSTL(const enginePortSTL&);

        //- Disallow default bitwise assignment
        void operator=(const enginePortSTL&);
        
        //- Calculate piston relative distance from minimum
        //  volume position, or top dead center (TDC)
        scalar relativeDistanceFromTDC(const scalar& crankAngle);
        
        //- Calculate crank-angles with piston at TDC and BDC
        void calcThetaAtTDCAndBDC();
        
        //- Calculate the coordinate system origin
        void calcCoordinateSystemOrigin();
        
        //- Calculate the coordinate rotation pointing outward 
        //  with respect to bottom patch position - e3
        void calcCoordinateRotationE3();
        
        //- Return the user-defined port motion,
        //  given crank angle in degrees
        scalar userMotion(const scalar& crankAngle);
        
        //- Check if found list of patches to move
        void checkFoundSTLPatchesToMove();


public:

    // Constructor

        //- Construct from dictionary
        enginePortSTL
        (
            const word& name,
            const scalar& cycleDuration,
            const dictionary& portDict,    
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& constantName,
            const fileName& globalCaseName,
            const fileName& controlDictName
        );


    // Destructor - default


    // Access

        //- Return port name
        const word& name() const
        {
            return name_;
        }
        
        //- Return dictionary including valve information
        const dictionary& dict() const
        {
            return portDict_;
        }
        
        //- Return port type
        const enginePortType& type() const
        {
            return type_;
        }
        
        //- Return port type name
        const word& typeName() const
        {
            return typeName_;
        }
        
        //- Return the port cylinder number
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
        
        //- Return user-defined port motion profile
        const graph& portMotionProfile() const
        {
            return portMotionProfile_;
        }
        
        //- Return list of patches names composing 
        //  the port STL surface that will be rigidely moved
        const wordList& portSTLPatchesToMove() const
        {
            return portSTLPatchesToMove_;
        }
        
        //- Return list of engine phases where the ports
        //  baffles are active.
        const wordList& portActiveEnginePhases() const
        {
            return portActiveEnginePhases_;
        }
        
        //- Mesh generation information
        
            //- Return the flag to avoid mesh
            //  generation and simulation
            //  inside a port, when not active.
            const bool& meshPortClosed() const
            {
                return meshPortClosed_;
            }
            
            //- Return the flag to specify if
            //  an STL geometry is needed for
            //  the mesh generation.
            const bool& useSTLForMesh() const
            {
                return useSTLForMesh_;
            }
            
            //- Return the flag to specify if
            //  mesh generation should involve
            //  the usage of 'snappyHexMesh'
            //  utility.
            const bool& useSnappyHexMeshForMesh() const
            {
                return useSnappyHexMeshForMesh_;
            }
        
        //- Return if the port cylinder number
        //  has been read
        const Switch& readCylNumb() const
        {
            return readCylNumb_;
        }
        
        //- Return if the list of engine phases where the ports
        //  baffles are active has been read.
        const Switch& readPortActiveEnginePhases() const
        {
            return readPortActiveEnginePhases_;
        }


    // Member Functions

        //- Calculate port relative displacement from minimum
        //  volume position, or top dead center (TDC)
        vector relativeDisplacementFromTDC
        (
            const scalar& crankAngle
        );
        
                
        //- Calculate port relative displacement from minimum
        //  volume position, or top dead center (TDC), to
        //  maximum volume position, or bottom dead center (BDC)
        vector relativeDisplacementFromTDCToBDC();
        
        
        //- Calculate port absolute displacement
        //  according to user-specified traslation in [m].
        //  -) userTrasl > 0 --> port moved towards
        //                       the user-defined direction.
        //  -) userTrasl < 0 --> port moved opposite to
        //                       the user-defined direction.
        vector absoluteDisplacement
        (
            const scalar& userTrasl
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
