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

\*---------------------------------------------------------------------------*/

#include "constrainedLaplacianFvMotionSolver.H"
#include "motionDiffusivity.H"
#include "fvmLaplacian.H"
#include "addToRunTimeSelectionTable.H"
#include "volPointInterpolation.H"
#include "fvMatrices.H"
#include "interpolationCellPoint.H"
#include "fixedValueFvPatchField.H"
#include "fixedValuePointPatchFields.H"
#include "interpolationCellPoint.H"
#include "interpolationCellPointFace.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(constrainedLaplacianFvMotionSolver, 0);

    addToRunTimeSelectionTable
    (
//        fvMotionSolver,
        motionSolver,
        constrainedLaplacianFvMotionSolver,
        dictionary
    );


}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::constrainedLaplacianFvMotionSolver::constrainedLaplacianFvMotionSolver
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    //fvMotionSolverCore(mesh),
    fvMotionSolver(mesh),
    basicMotionSolver(mesh, dict, typeName),


    cellMotionU_
    (
        IOobject
        (
            "cellMotionU",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        fvMesh_
    ),

    pointMotionUPtr_(NULL),

    diffusivityPtr_
    (
        motionDiffusivity::New(fvMesh_, coeffDict().lookup("diffusivity"))
    )

{

    pointMotionUPtr_ = new pointVectorField
    (
        IOobject
        (
            "pointMotionU",
            fvMesh_.time().timeName(),
            fvMesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        pointMesh::New(fvMesh_),
        dimensionedVector
        (
            "cellMotionU",
            cellMotionU_.dimensions(),
            vector::zero
        ),
        pointMotionBoundaryTypes(cellMotionU_)
    );

}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::constrainedLaplacianFvMotionSolver::~constrainedLaplacianFvMotionSolver()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //



void Foam::constrainedLaplacianFvMotionSolver::movePoints(const pointField& p)
{
    // No local data that needs adapting.
}


void Foam::constrainedLaplacianFvMotionSolver::computeMotionU() const
{

    volPointInterpolation::New(fvMesh_).interpolate
    (
        cellMotionU_,
        *pointMotionUPtr_
    );

}

Foam::tmp<Foam::pointField>
Foam::constrainedLaplacianFvMotionSolver::curPointsFromPointMotionU() const
{

    tmp<pointField> tcurPoints
    (
        fvMesh_.points()
      + fvMesh_.time().deltaT().value()*pointMotionU().primitiveField()
    );

    twoDCorrectPoints(tcurPoints.ref());

    return tcurPoints;
}



Foam::tmp<Foam::pointField>
Foam::constrainedLaplacianFvMotionSolver::curPoints() const
{

    pointVectorField pMotionU = *pointMotionUPtr_;

    volPointInterpolation::New(fvMesh_).interpolate
    (
        cellMotionU_,
        *pointMotionUPtr_
    );

    tmp<pointField> tcurPoints
    (
        fvMesh_.points()
      + fvMesh_.time().deltaT().value()*pointMotionU().primitiveField()
    );

    twoDCorrectPoints(tcurPoints.ref());

    return tcurPoints;
}


void Foam::constrainedLaplacianFvMotionSolver::solve()
{

    // The points have moved so before interpolation update
    // the fvMotionSolver accordingly

    movePoints(fvMesh_.points());

    diffusivityPtr_->correct();

    pointMotionU().boundaryFieldRef().updateCoeffs();

    tmp<fvVectorMatrix> tmotionEquation
    (
        fvm::laplacian
        (
            diffusivityPtr_->operator()(),
            cellMotionU_,
            "laplacian(diffusivity,cellMotionU)"
        )
    );

    fvVectorMatrix& motionEquation = tmotionEquation.ref();

    applyConstraints(motionEquation);

    motionEquation.solve();
    /*
    for(label nIter = 0; nIter < 10; nIter++)
    {
        motionEquation.solve("cellMotionUPartial");
    }
    motionEquation.solve("cellMotionUFinal");
    */
    
    clearConstraints();

}

//- Set point motion constraints
void Foam::constrainedLaplacianFvMotionSolver::setConstraint
(
    const label cellID,
    const vector& fixedVel
)
{
    fixedCells_.append(cellID);
    fixedVelocity_.append(fixedVel);
}


void Foam::constrainedLaplacianFvMotionSolver::updateMesh
(
    const mapPolyMesh& mpm
)
{

    motionSolver::updateMesh(mpm);

    deleteDemandDrivenData(pointMotionUPtr_);

    pointMotionUPtr_ = new pointVectorField
    (
        IOobject
        (
            "pointMotionU",
            fvMesh_.time().timeName(),
            fvMesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        pointMesh::New(fvMesh_),
        dimensionedVector
        (
            "cellMotionU",
            cellMotionU_.dimensions(),
            vector::zero
        ),
        pointMotionBoundaryTypes(cellMotionU_)
    );

    // Update diffusivity. Note two stage to make sure old one is de-registered
    // before creating/registering new one.
    diffusivityPtr_.reset(NULL);
    diffusivityPtr_ = motionDiffusivity::New(fvMesh_, coeffDict().lookup("diffusivity"));
}

void Foam::constrainedLaplacianFvMotionSolver::applyConstraints
(
    fvVectorMatrix& matrix
)
{

    labelList cells = fixedCells_.shrink();
    vectorField velocity(cells.size(), vector::zero);

    forAll(velocity, i)
    {
        velocity[i]  = fixedVelocity_[i];
    }


    matrix.setValues(cells, velocity);


}

void Foam::constrainedLaplacianFvMotionSolver::clearConstraints()
{

    fixedCells_.clear();
    fixedVelocity_.clear();

}

Foam::wordList Foam::constrainedLaplacianFvMotionSolver::pointMotionBoundaryTypes
(
    const volVectorField& cellMotionU
)
{

    wordList pointMotionUBoundaryNames = cellMotionU.boundaryField().types();

    forAll(pointMotionUBoundaryNames, i)
    {
        Info << pointMotionUBoundaryNames[i] << endl;
        if(pointMotionUBoundaryNames[i] == "directMapped")
        {
            pointMotionUBoundaryNames[i] = fixedValuePointPatchField<vector>::typeName;
        }
    }

    pointMesh pMesh(fvMesh_);

    pointMotionUBoundaryNames.setSize(pMesh.boundary().size());

    if(pMesh.boundary().size() > fvMesh_.boundary().size())
    {
        pointMotionUBoundaryNames[pMesh.boundary().size() - 1] = "global";
    }

    return pointMotionUBoundaryNames;
}





// ************************************************************************* //
