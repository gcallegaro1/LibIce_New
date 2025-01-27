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
    crankConRodPistonSTL

Description
    Class for manipulating the STL surface of an engine piston moved
    by a crank/connetcting-rod kinematics.

SourceFiles
    crankConRodPistonSTL.C
    
\*---------------------------------------------------------------------------*/

#ifndef crankConRodPistonSTL_H
#define crankConRodPistonSTL_H

#include "triSurface.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "crankConRod.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class crankConRodPistonSTL Declaration
\*---------------------------------------------------------------------------*/

class crankConRodPistonSTL
{
public:

    // Public data types

        //- Enumeration specifying crankConRodPiston type
        enum crankConRodPistonType
        {
            ccrpGENERIC,
            ccrpCOMPRESSOR,
            ccrpEXPANDER
        };
        
        //- Piston type name
        static const NamedEnum<crankConRodPistonType, 3>
            crankConRodPistonTypeName_;
            
        //- Convert word to crankConRodPistonType
        static crankConRodPistonType wordToCrankConRodPistonType
        (
            const word& type
        );


private:

    // Private Data

        //- Piston name
        const word name_;
        
        //- Dictionary including piston information
        const dictionary pistonDict_;
        
        //- Piston type
        const crankConRodPistonType type_;
        
        //- Piston type name
        const word typeName_;
        
        //- Piston of cylinder number
        const label cylNumb_;
        
        //- Engine time pointer
        autoPtr<engineTime> runTimePtr_;
        
        //- Engine time of type crankConRod
        const crankConRod& runTime_;
        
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
            
        //- STL patches names composing 
        //  the piston STL surface that
        //  will be rigidely moved
        wordList pistonSTLPatchesToMove_;
            
        //- STL patches names composing
        //  the liner surfaces that need
        //  to be moved and deformed as accordion
        wordList linerSTLPatchesToMove_;
            
        //- Flags to detect if default entries are modified by the user
        
        Switch readCylNumb_;
        Switch readCoordinateSystemType_;
        Switch readCoordinateSystemOrigin_;
        Switch readCoordinateRotationType_;
        Switch readCoordinateRotationE3_;
        Switch readPistonSTLPatchesToMove_;
        Switch readLinerSTLPatchesToMove_;
        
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
        crankConRodPistonSTL(const crankConRodPistonSTL&);

        //- Disallow default bitwise assignment
        void operator=(const crankConRodPistonSTL&);
        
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


public:

    // Constructor

        //- Construct from dictionary
        crankConRodPistonSTL
        (
            const word& name,
            const dictionary& pistonDict,    
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& globalCaseName,
            const fileName& controlDictName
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
            return pistonDict_;
        }
        
        //- Return piston type
        const crankConRodPistonType& type() const
        {
            return type_;
        }
        
        //- Return piston type name
        const word& typeName() const
        {
            return typeName_;
        }
        
        //- Return the piston cylinder number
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
        
        //- Return list of patches names composing 
        //  the piston STL surface that will be rigidely moved
        const wordList& pistonSTLPatchesToMove() const
        {
            return pistonSTLPatchesToMove_;
        }
        
        //- Return list of patches names composing 
        //  the liner surfaces that need
        //  to be moved and deformed as accordion
        const wordList& linerSTLPatchesToMove() const
        {
            return linerSTLPatchesToMove_;
        }
        
        //- Return if the piston cylinder number
        //  has been read
        const Switch& readCylNumb() const
        {
            return readCylNumb_;
        }


    // Member Functions

        //- Calculate piston relative displacement from minimum
        //  volume position, or top dead center (TDC)
        vector relativeDisplacementFromTDC
        (
            const scalar& crankAngle
        );
        
                
        //- Calculate piston relative displacement from minimum
        //  volume position, or top dead center (TDC), to
        //  maximum volume position, or bottom dead center (BDC)
        vector relativeDisplacementFromTDCToBDC();
        
        
        //- Calculate piston absolute displacement
        //  according to user-specified traslation in [m].
        //  -) userTrasl > 0 --> piston moved towards
        //                       the cylinder head (TDC).
        //  -) userTrasl < 0 --> piston moved opposite to
        //                       the cylinder head (BDC).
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
