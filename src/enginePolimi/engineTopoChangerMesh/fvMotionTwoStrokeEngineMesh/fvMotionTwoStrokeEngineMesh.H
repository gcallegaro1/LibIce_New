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

CLASS
    fvMotionTwoStrokeEngineMesh

DESCRIPTION

*/
// ------------------------------------------------------------------------- //

/*---------------------------------------------------------------------------*\
                 |
   ------        |   Lib-ICE
  ========       |   Libraries and solvers for IC engine modeling
 |   o    |      |   using the OpenFOAM technology.
     \\          |   Developed by the Internal Combustion Engine Group
                 |   Department of Energy
  Lib-ICE        |   Politecnico di Milano
                 |
\*---------------------------------------------------------------------------*/


#ifndef fvMotionTwoStrokeEngineMesh_H
#define fvMotionTwoStrokeEngineMesh_H

#include "engineTopoChangerMesh.H"
#include "enginePiston.H"
#include "motionSolver.H"
#include "polyPatchID.H"
#include "accordionValveBank.H"
#include "twoDPointCorrector.H"
#include "constrainedLaplacianFvMotionSolver.H"
#include "faceSet.H"
#include "pointSet.H"
#include "cellSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Class forward declarations

/*---------------------------------------------------------------------------*\
                           Class lateralValves Declaration
\*---------------------------------------------------------------------------*/

class fvMotionTwoStrokeEngineMesh
:
    public engineTopoChangerMesh
{
    // Private data

        //- Piston patch
        enginePiston piston_;

        //- Lateral valves
        accordionValveBank valves_;

        //- Piston Position
        scalar pistonPosition_;

        //- Virtual piston position (pistonPosition + offSet)
        scalar virtualPistonPosition_;

        //- deckHeight
        scalar deckHeight_;

        //- dynamicMeshDict
        IOdictionary dynamicMeshDict_;

        //- Motion solver
        constrainedLaplacianFvMotionSolver motionSolver_;

        //- Cylinder head name
        word cylinderHeadName_;

        //- Cylinder head name
        word linerName_;

        //- PistonFaceSet
//        word pistonAuxPoints_;

        //- PistonFaceSet
        word headCellSetName_;

        //- Cylinder points name
        word cylinderPointSetName_;

        Switch constrainCylinderDeformation_;
        scalar deltaHead_;

        Switch moveLiner_;

        scalar pistonOffset_;
        scalar linerOffset_;

        scalar valveBottomOffset_;

        dimensionedScalar clearance_;

        wordList movingPistonPatches_;

        wordList fixedPatches_;

        word fixedPointsName_;
        
        Switch fixLinerPoints_;
        
        dimensionedScalar bore_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        fvMotionTwoStrokeEngineMesh(const fvMotionTwoStrokeEngineMesh&);

        //- Disallow default bitwise assignment
        void operator=(const fvMotionTwoStrokeEngineMesh&);

        //- Check if all patches exist, then calculate virtualPistonPosition,
        //- pistonPosition and deckHeight for the first time
        void checkAndCalculate();

        //- Calculate the virtualPistonPosition,
        void setVirtualPositions();

        bool realDeformation() const;


public:

    //- Runtime type information
    TypeName("fvMotionTwoStrokeEngineMesh");


    // Constructors

        //- Construct from database
        explicit fvMotionTwoStrokeEngineMesh(const IOobject& io, bool addZonesAndModifiers);


    // Destructor - default


    // Member Functions

        inline const enginePiston& piston() const;
        inline const accordionValveBank& valves() const;
        inline const scalar& pistonPosition() const;
        inline scalar& pistonPosition();
        inline const scalar& virtualPistonPosition() const;
        inline scalar& virtualPistonPosition();
        inline const scalar& deckHeight() const;
        inline scalar& deckHeight();


        //- Return true for mesh deformation mode
        bool deformation() const
        {
            return true;
        }

        //- Return number of valves
        label nValves() const
        {
            return valves_.size();
        }

        //- Add valve and piston zones and modifiers
        void addMeshZones();

        //- Move and morph
        virtual bool update();

        //- Set boundary velocities
        void setBoundaryVelocity(volVectorField& U);

        //- Generate the mesh from a series of square blocks
        void generateMesh(){};
        
        virtual scalarField maxValvesLift();

        virtual scalarField curValvesLift();
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#include "fvMotionTwoStrokeEngineMeshI.H"

#endif

// ************************************************************************* //
