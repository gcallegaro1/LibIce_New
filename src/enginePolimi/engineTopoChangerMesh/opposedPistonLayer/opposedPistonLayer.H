/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2005-2007 Tommaso Lucchini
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

DESCRIPTION
    Engine mesh class with dynamic layering on the piston patch.

C++
    listOfSourceFiles
        addOpposedPistonLayerModifiers.C
        opposedPistonLayer.C
    endListOfSourceFiles

AUTHOR

    Tommaso Lucchini, Politecnico di Milano.


*/
// ------------------------------------------------------------------------- //

#ifndef opposedPistonLayer_H
#define opposedPistonLayer_H

#include "engineTopoChangerMesh.H"
#include "enginePiston.H"
#include "motionSolver.H"
#include "polyPatchID.H"
#include "polyMesh.H"
#include "volPointInterpolation.H"
#include "crankConRod.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Class forward declarations

/*---------------------------------------------------------------------------*\
                           Class opposedPistonLayer Declaration
\*---------------------------------------------------------------------------*/

class opposedPistonLayer
:
    public engineTopoChangerMesh
{
    // Private data

        //- Piston 1 patch
        enginePiston piston1_;
        
        //- Piston 2 patch
        enginePiston piston2_;

        //- Layering-to-deformation switch in crank-angle degrees
        scalar deformSwitch_;
        
        //- User-provide name of the liner patch
        word linerName_;

        //- name of the head pointSet
        word headPointsSetName_;

        //- Piston 1 Position
        scalar piston1Position_;
        
        //- Piston 2 Position
        scalar piston2Position_;

        //- Virtual piston 1 position (pistonPosition + offSet)
        scalar virtualPiston1Position_;
        
        //- Virtual piston 2 position (pistonPosition + offSet)
        scalar virtualPiston2Position_;

        //- deckHeight (user-defined)
        scalar deckHeight_;

        //- 
        Switch scalePoints_;

        //- 
        Switch movePointsBelowPiston_;

        //- fix points in cyclic patch
        Switch fixCyclicPoints_;

        //- Layering-to-deformation switch in crank-angle degrees
        scalar expansionAngle_;

        //- fix points in symmetry plane patch
        Switch fixSymmetryPoints_;
        scalar symmetryRadius_;
        
        //- Activation of simplePistonEngineMesh mode
        Switch simplePistonMeshMovement_;
        scalar pistoPositionThres_;
        scalar radius_;
        scalar xCylCentreCoord_;
        scalar yCylCentreCoord_;
        scalar frozenTopThres_;
        scalar frozenBottomThres_;
        scalar deltaPos_;
        
    // Private Member Functions

        //- Disallow default bitwise copy construct
        opposedPistonLayer(const opposedPistonLayer&);

        //- Disallow default bitwise assignment
        void operator=(const opposedPistonLayer&);

        //- Make layering modifiers live
        void makeLayersLive();

        //- Check if all patches exist, then calculate virtualPistonPosition,
        //- pistonPosition and deckHeight for the first time
        void checkAndCalculate();

        //- Calculate the virtualPistonPosition,
        void setVirtualPistonPosition();

        //- Add valve and piston zones and modifiers
        void addMeshZones();

        //- Add valve and piston zones and modifiers
        void addMeshModifiers();

        //- Add valve and piston zones and modifiers
        void addZonesAndModifiers();

public:

    //- Runtime type information
    TypeName("opposedPistonLayer");


    // Constructors

        //- Construct from database
        explicit opposedPistonLayer(const IOobject& io, bool addZonesAndModifiers);


    // Destructor

        virtual ~opposedPistonLayer();

    // Member Functions


        const scalar& piston1Position() const
        {
            return piston1Position_;
        }

        scalar& piston1Position()
        {
            return piston1Position_;
        }
        
        const scalar& piston2Position() const
        {
            return piston2Position_;
        }

        scalar& piston2Position()
        {
            return piston2Position_;
        }

        const scalar& virtualPiston1Position() const
        {
            return virtualPiston1Position_;
        }

        scalar& virtualPiston1Position()
        {
            return virtualPiston1Position_;
        }
        
        const scalar& virtualPiston2Position() const
        {
            return virtualPiston2Position_;
        }

        scalar& virtualPiston2Position()
        {
            return virtualPiston2Position_;
        }

        /*const scalar& deckHeight() const
        {
            return deckHeight_;
        }

        scalar& deckHeight()
        {
            return deckHeight_;
        }*/

        const enginePiston& piston1() const
        {
            return piston1_;
        }
        
        const enginePiston& piston2() const
        {
            return piston2_;
        }


        //- Return true for mesh deformation mode
        bool deformation() const
        {    

            if ( isA<crankConRod>(engTime()) )
            {
            
                const crankConRod& ccr =
                    refCast<const crankConRod>(engTime());
    
                return 
                (
                    ccr.thetaRevolution() > -deformSwitch_
                    && 
                    ccr.thetaRevolution() < deformSwitch_
                );

            }
            else
            {
                return false;
            }
            
        }

        //- Move and morph
        virtual bool update();

        //- Set boundary velocities
        void setBoundaryVelocity(volVectorField& U){};

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
