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

#include "fvMotionZonesEngineMesh.H"
#include "surfaceFields.H"
#include "regionSplit.H"
#include "mixedFvPatchFields.H"
#include "mapPolyMesh.H"

#include "fixedValueFvPatchFields.H"
#include "symmetryFvPatch.H"

#include "fvc.H"
#include "fvm.H"

#include "symmetryFvPatch.H"
#include "wedgeFvPatch.H"
#include "emptyFvPatch.H"
#include "zeroGradientFvPatchFields.H"

#include "fixedValueFvPatchFields.H"
#include "zeroGradientFvPatchFields.H"
#include "constrainedLaplacianFvMotionSolver.H"

#include "mixedFvPatchFields.H"
//#include "mixedPointPatchFields.H"
//#include "pointVectorField.H"
//#include "directMappedFvPatch.H"

#include "pointPatchFields.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool Foam::fvMotionZonesEngineMesh::update()
{

    scalar deltaZ = engTime().pistonDisplacement().value();

    // deltaZ set to zero, FIXED PISTON POSITION
    deltaZ = 0.0;

    virtualPistonPosition() += deltaZ;

    pointField newPoints = points();
	
	
    {

#		include "setValveMotionBoundaryConditionFvMotionZonesEngineMesh.H"
#		include "setPistonMotionBoundaryConditionFvMotionZonesEngineMesh.H"

        Info << "piston motion" << endl;

        DynamicList<label> constrainedCells(cells().size());
        DynamicList<vector> constrainedVelocity(constrainedCells.size());

#       include "setFvMotionZonesEngineMeshConstraints.H"

        labelList constrainedCellsList(constrainedCells.shrink());
        vectorField constrainedVelocityField(constrainedVelocity.shrink());

        forAll (constrainedCellsList, i)
        {
            motionSolver_.setConstraint
            (
                constrainedCellsList[i],
                constrainedVelocityField[i]
            );
        }

        motionSolver_.solve();

        //set to zero the motion U along the x and y directions

        newPoints = motionSolver_.curPoints();

        if (engTime().foundObject<surfaceScalarField>("phi"))
        {
            surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

            const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

            const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

            bool absolutePhi = false;
            if (moving())
            {
                phi += fvc::interpolate(rho)*fvc::meshPhi(rho, U);
                absolutePhi = true;
            }

            movePoints(newPoints);

            if (absolutePhi)
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            movePoints(newPoints);
        }


        setVirtualPositions();

    }
	

/*
//    pointField oldPointsNew = oldPoints();
    pointField oldPointsNew = oldAllPoints();
    newPoints = points();
    movePoints(newPoints);
    Info << "max mesh phi before = " << max((phi())) << endl;
    Info << "min mesh phi before = " << min((phi())) << endl;


    Info << "max mesh phi after = " << max((phi())) << endl;
    Info << "min mesh phi after = " << min((phi())) << endl;
*/
    return false;
}
