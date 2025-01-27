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
    engineSTLChanger

Description
    Class for manipulating an engine STL surface

SourceFiles
    engineSTLChanger.C
    
\*---------------------------------------------------------------------------*/

#ifndef engineSTLChanger_H
#define engineSTLChanger_H

#include "triSurface.H"
#include "dictionary.H"
#include "engineValveSTLBank.H"
#include "crankConRodPistonSTLBank.H"
#include "enginePortSTLBank.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class engineSTLChanger Declaration
\*---------------------------------------------------------------------------*/

class engineSTLChanger
{
    // Private Data
    
        //- Dictionary including STL surface information
        const dictionary& dict_;
        
        //- Engine STL complete surface
        const triSurface& engineSTLSurf_;
        
        //- All engine valves
        engineValveSTLBank valvesSTL_;
        
        //- All engine piston moved with the crank/con-rod kinematics
        crankConRodPistonSTLBank cCRPistonSTL_;
        
        //- All engine ports
        enginePortSTLBank portsSTL_;
        
        //- TO BE IMPLEMENTED -->  check that ALL valves lift profiles
        //                          are defined between (0 - cycleDuration)
        //                          comparing the max(x) of each profile
        //                          and rising an error in case of differences!
        
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        engineSTLChanger(const engineSTLChanger&);

        //- Disallow default bitwise assignment
        void operator=(const engineSTLChanger&);
        
        //- Move provided STLPoints of a selected 
        //  list of patches (provided by patchesIndexes) 
        //  inside a list of triangles (labelledSTLSurf)
        //  of a specified displacement (surfaceDisplacement).
        void moveSTLPoints
        (
            const vector& surfaceDisplacement,
            const labelList& patchesIndexes,
            const List<labelledTri>& labelledSTLSurf,
            pointField& STLPoints
        );
        
        //- Check if patches to move exist inside
        //  engineSTLSurf_ and extract their indexes
        labelList getPatchesToMoveIndexes
        (
            const wordList& patchesToMoveNames
        );


public:

    // Constructor

        //- Construct from dictionary
        engineSTLChanger
        (
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& constantName,
            const fileName& systemName,
            const dictionary& dict,
            const triSurface& engineSTLSurf,
            const scalar& cycleDuration
        );


    // Destructor - default


    // Access

        const dictionary& dict() const
        {
            return dict_;
        }
        
        const triSurface& engineSTLSurf() const
        {
            return engineSTLSurf_;
        }
        
        const engineValveSTLBank& engineValveSTL() const
        {
            return valvesSTL_;
        }
        
        const crankConRodPistonSTLBank& crankConRodPistonSTL() const
        {
            return cCRPistonSTL_;
        }
        
        const enginePortSTLBank& enginePortSTL() const
        {
            return portsSTL_;
        }


    // Member Functions

        //- Move engine STL surface according to specified crank-angle.
        //  The engine STL must have:
        //  -) engineValvesSTL --> minLift position
        //  -) crankConRodPistonSTL --> TDC position
        //  -) enginePortSTL --> reference position with piston at TDC
        //  The "keepOpenEngineValvesSTLTypes" is the list of
        //  engineValvesSTL types that must be kept opened in any case.
        //  The "keepClosedEngineValvesSTLTypes" is the list of
        //  engineValvesSTL types that must be closed in any case.
        triSurface moveEngineSTL
        (
            const scalar& crankAngle,
            const wordList& keepOpenEngineValvesSTLTypes,
            const wordList& keepClosedEngineValvesSTLTypes
        );
        
        //- Move engine STL surface to achieve:
        //  -) piston at top dead center (TDC)
        //  -) closed valves
        //  -) ports at their position with piston at TDC
        triSurface closedValvPistTDCEngineSTL();
        
        //- Move engine STL surface to achieve:
        //  -) piston at bottom dead center (BDC)
        //  -) closed valves
        //  -) ports at their position with piston at BDC
        triSurface closedValvPistBDCEngineSTL();
        
        //- Move engine STL surface according to:
        //  -) specified absolute lifts (from valve seat), for valves, in [m].
        //  -) specified absolute absolute displacements, for pistons, in [m].
        //  -) specified absolute absolute motion, for ports, in [m].
        //  Valves, pistons and ports movement can be activated separately.
        //  The userLiftList will be applied with respect to
        //  valve seat position; positive values will open each valve.
        //  The userTraslList will move pistons towards the cylinder head (TDC)
        //  if positive, otherwise (if negative) they will move pistons
        //  opposite to the cylinder head (BDC).
        //  The userMoveList will move ports (if non static) towards the
        //  cylinder head (TDC) or the user-specified direction
        //  if positive, otherwise (if negative) they will move non-static ports
        //  opposite to the cylinder head (BDC) or the user-specified direction.
        triSurface manualMoveEngineSTL
        (
            const boolList& moveEngineValve,
            const scalarList& userLiftList,
            const boolList& moveCrankConRodPiston,
            const scalarList& userTraslList,
            const boolList& moveEnginePort,
            const scalarList& userMoveList
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
