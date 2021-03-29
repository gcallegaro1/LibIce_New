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

#include "deformingCylinderEngineMesh.H"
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

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool Foam::deformingCylinderEngineMesh::update()
{

    scalar deltaZ = engTime().pistonDisplacement().value();

    // deltaZ set to zero, FIXED PISTON POSITION
    deltaZ = 0.0;

    virtualPistonPosition() += deltaZ;

    pointField newPoints = points();


    {

#       include "setPistonMotionBoundaryConditionDeformingCylinderEngineMesh.H"

        Info << "piston motion" << endl;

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


    return false;
}
