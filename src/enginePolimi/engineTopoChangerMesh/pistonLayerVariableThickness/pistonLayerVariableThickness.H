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
        pistonLayerVariableThickness.C
    endListOfSourceFiles


AUTHOR

    Giovanni Gianetti, Politecnico di Milano.


*/
// ------------------------------------------------------------------------- //

#ifndef pistonLayerVariableThickness_H
#define pistonLayerVariableThickness_H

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
                           Class pistonLayerVariableThickness Declaration
\*---------------------------------------------------------------------------*/

class pistonLayerVariableThickness
:
    public engineTopoChangerMesh
{
    // Private data

        //- Piston patch
        enginePiston piston_;

        //- Layering-to-deformation switch in crank-angle degrees
        scalar deformSwitch_;

        //- name of the head pointSet
        word headPointsSetName_;

        //- Piston Position
        scalar pistonPosition_;

        //- Virtual piston position (pistonPosition + offSet)
        scalar virtualPistonPosition_;

        //- deckHeight
        scalar deckHeight_;

        //- deckHeight
        Switch scalePoints_;

        //- deckHeight
        Switch movePointsBelowPiston_;

        //- fix points in cyclic patch
        Switch fixCyclicPoints_;

        //- Layering-to-deformation switch in crank-angle degrees
        scalar expansionAngle_;

        //- fix points in symmetry plane patch
        Switch fixSymmetryPoints_;
        scalar symmetryRadius_;
        
    // Private Member Functions

        //- Disallow default bitwise copy construct
        pistonLayerVariableThickness(const pistonLayerVariableThickness&);

        //- Disallow default bitwise assignment
        void operator=(const pistonLayerVariableThickness&);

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

        //- Add always valve and piston zones and modifiers (for constructor)
        void addAlwaysMeshModifiers();

        //- Add valve and piston zones and modifiers
        void addZonesAndModifiers();

        //- Add always valve and piston zones and modifiers (for constructor)
        void addAlwaysZonesAndModifiers();

public:

    //- Runtime type information
    TypeName("pistonLayerVariableThickness");


    // Constructors

        //- Construct from database
        explicit pistonLayerVariableThickness(const IOobject& io, bool addZonesAndModifiers);


    // Destructor

        virtual ~pistonLayerVariableThickness();

    // Member Functions


        const scalar& pistonPosition() const
        {
            return pistonPosition_;
        }

        scalar& pistonPosition()
        {
            return pistonPosition_;
        }

        const scalar& virtualPistonPosition() const
        {
            return virtualPistonPosition_;
        }

        scalar& virtualPistonPosition()
        {
            return virtualPistonPosition_;
        }

        const scalar& deckHeight() const
        {
            return deckHeight_;
        }

        scalar& deckHeight()
        {
            return deckHeight_;
        }


        const enginePiston& piston() const
        {
            return piston_;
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
