// The FOAM Project // File: flatLayerAR.H
/*
-------------------------------------------------------------------------------
 =========         | Class Interface
 \\      /         |
  \\    /          | Name:   flatLayerAR
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
CLASS
    flatLayerAR

DESCRIPTION
    Engine mesh class with dynamic layering on the piston patch. It can be used
    also with *.neu or *.msh files, since it creates the pistonLayer faces
    differently.

C++
    listOfSourceFiles
        addflatLayerARModifiers.C
        flatLayerAR.C
    endListOfSourceFiles

AUTHOR
    Tommaso Lucchini

*/
// ------------------------------------------------------------------------- //

#ifndef flatLayerAR_H
#define flatLayerAR_H

#include "engineTopoChangerMesh.H"
#include "simpleEnginePiston.H"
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
                           Class flatLayerAR Declaration
\*---------------------------------------------------------------------------*/

class flatLayerAR
:
    public engineTopoChangerMesh
{
    // Private data

        //- Piston patch
        simpleEnginePiston piston_;

        //- Layering-to-deformation switch in crank-angle degrees
        scalar deformSwitch_;

        //- Tolerance used when the piston faceZone is created
        scalar delta_;

        //- Distance from the piston patch
        scalar offSet_;

        //- Piston Position
        scalar pistonPosition_;

        //- Virtual piston position (pistonPosition + offSet)
        scalar virtualPistonPosition_;

        //- deckHeight
        scalar deckHeight_;
        
        //- deform with clearance
        Switch clearanceDeformation_;
        
        //- min clearance
        scalar minClearance_;
        
    // Private Member Functions

        //- Disallow default bitwise copy construct
        flatLayerAR(const flatLayerAR&);

        //- Disallow default bitwise assignment
        void operator=(const flatLayerAR&);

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
    TypeName("flatLayerAR");


    // Constructors

        //- Construct from database
        explicit flatLayerAR(const IOobject& io, bool addZonesAndModifiers);


    // Destructor

        virtual ~flatLayerAR();

    // Member Functions

        const scalar& delta() const
        {
            return delta_;
        }

        scalar& delta()
        {
            return delta_;
        }

        const scalar& offSet() const
        {
            return offSet_;
        }

        scalar& offSet()
        {
            return offSet_;
        }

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
        


        const simpleEnginePiston& piston() const
        {
            return piston_;
        }

        //- Return true for mesh deformation mode
        bool deformation() const
        {    
    
            if(clearanceDeformation_)
            {
                if((deckHeight() - pistonPosition()) < minClearance_)
                {
                    return true;
                }
            }        
            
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
        void setBoundaryVelocity(volVectorField& U);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
