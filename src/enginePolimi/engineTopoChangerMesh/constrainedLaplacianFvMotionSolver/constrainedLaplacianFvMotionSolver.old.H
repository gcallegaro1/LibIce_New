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
    Foam::constrainedLaplacianFvMotionSolver

Description
    Mesh motion solver for an fvMesh.  Based on solving the cell-centre
    Laplacian for the motion velocity.

SourceFiles
    constrainedLaplacianFvMotionSolver.C

\*---------------------------------------------------------------------------*/

#ifndef constrainedLaplacianFvMotionSolver_H
#define constrainedLaplacianFvMotionSolver_H

#include "velocityMotionSolver.H"
#include "fvMotionSolver.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward class declarations
class motionDiffusivity;

/*---------------------------------------------------------------------------*\
              Class constrainedLaplacianFvMotionSolver Declaration
\*---------------------------------------------------------------------------*/

class constrainedLaplacianFvMotionSolver
:
    public velocityMotionSolver,
    public fvMotionSolver
{
    // Private data

        //- Cell-centre motion field
        mutable volVectorField cellMotionU_;

        //- Point motion field
//        mutable pointVectorField pointMotionU_;

        //- Point motion field
        mutable pointVectorField* pointMotionUPtr_;

        //- Diffusivity used to control the motion
        autoPtr<motionDiffusivity> diffusivityPtr_;

        //- List of constrained points
        DynamicList<label> fixedCells_;

        //- List of constrained velocities
        DynamicList<vector> fixedVelocity_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        constrainedLaplacianFvMotionSolver
        (
            const constrainedLaplacianFvMotionSolver&
        );

        //- Disallow default bitwise assignment
        void operator=(const constrainedLaplacianFvMotionSolver&);

        void applyConstraints(fvVectorMatrix& matrix);

        wordList pointMotionBoundaryTypes
        (
            const volVectorField& cellMotionU
        );



public:

    //- Runtime type information
    TypeName("constrainedLaplacianFvMotionSolver");


    // Constructors

        //- Construct from polyMesh and dictionary
        constrainedLaplacianFvMotionSolver
        (
            const polyMesh&,
            const dictionary&
        );

        //- Disallow default bitwise copy construction
        constrainedLaplacianFvMotionSolver
        (
            const constrainedLaplacianFvMotionSolver&
        );

    // Destructor

        virtual ~constrainedLaplacianFvMotionSolver();


    // Member Functions

        //- Return reference to the point motion velocity field
        pointVectorField& pointMotionU()
        {
//            return pointMotionU_;
            return *pointMotionUPtr_;
        }

        //- Return const reference to the point motion velocity field
        const pointVectorField& pointMotionU() const
        {
//            return pointMotionU_;
            return *pointMotionUPtr_;
        }

        //- Return reference to the cell motion velocity field
        volVectorField& cellMotionU()
        {
            return cellMotionU_;
        }

        //- Return const reference to the cell motion velocity field
        const volVectorField& cellMotionU() const
        {
            return cellMotionU_;
        }

        //- Return point location obtained from the current motion field
        virtual tmp<pointField> curPoints() const;

        //
        void computeMotionU() const;

        //-
        virtual tmp<pointField> curPointsFromPointMotionU() const;

        //- Solve for motion
        virtual void solve();

        //- Update topology
        virtual void updateMesh(const mapPolyMesh&);


        //- Set point motion constraints
        void setConstraint
        (
            const label cellID,
            const vector& fixedVel
        );

        //- Clear constraints
        void clearConstraints();

        //- Clear constraints
        void applyConstraints();

        void movePoints(const pointField& p);

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const velocityLaplacianFvMotionSolver&) = delete;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //
