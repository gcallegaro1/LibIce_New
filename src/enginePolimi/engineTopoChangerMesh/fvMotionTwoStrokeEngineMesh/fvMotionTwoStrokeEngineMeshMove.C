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

#include "fvMotionTwoStrokeEngineMesh.H"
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


bool Foam::fvMotionTwoStrokeEngineMesh::update()
{

    scalar deltaZ = engTime().pistonDisplacement().value();

    // deltaZ set to zero, FIXED PISTON POSITION
    deltaZ = 0.0;

    virtualPistonPosition() += deltaZ;

    pointField newPoints = points();


    {

        volVectorField& motionU = motionSolver_.cellMotionU();
        pointVectorField& pointMotionU = motionSolver_.pointMotionU();

        volVectorField::Boundary& bmotionU = motionU.boundaryFieldRef();
        pointVectorField::Boundary& bpointMotionU = pointMotionU.boundaryFieldRef();

#       include "setValveMotionBoundaryConditionFvMotionTwoStrokeEngineMesh.H"

#       include "fixLinerPoints.H"

//#       include "setPistonMotionBoundaryConditionFvMotionTwoStrokeEngineMesh.H"

        Info << "piston motion" << endl;

        DynamicList<label> constrainedCells(cells().size());
        DynamicList<vector> constrainedVelocity(constrainedCells.size());

#       include "setFvMotionTwoStrokeEngineMeshConstraints.H"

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

        newPoints = motionSolver_.curPoints();

        //set to zero the motion U along the x and y directions

        scalar minZValveDH = deckHeight();

        Info << "Min Z Valve = " << deckHeight() << endl;

        scalar minZValve = GREAT;

        forAll(valves_, valvei)
        {
            if(valves_[valvei].bottomPatchID().index() > -1)
            {

                scalar curMinZValve = min
                (
                    boundary()[valves_[valvei].bottomPatchID().index()].patch().localPoints()
                ).z();


                reduce(curMinZValve, minOp<scalar>());
                if(curMinZValve < minZValve)
                {
                    minZValve = curMinZValve;
                }
            }
        }

        //Info << "Min Z Valve pre = " << minZValve << endl;

        minZValve = min(minZValve, minZValveDH) - valveBottomOffset_;

        //Info << "Min Z Valve post = " << minZValve << endl;

        label cylinderPointsID = pointZones().findZoneID("cylinderPoints");

        const pointZone& cylinderPoints = pointZones()[cylinderPointsID];
        
        //Info << "piston position = " << pistonPosition() << endl;
        //Info << "piston offset = " << pistonOffset_ << endl;

        forAll(cylinderPoints, cpi)
        {

            label pointi = cylinderPoints[cpi];
            
            /*
            Info << "newPoints = " << newPoints[pointi].z() 
                    << ", pistonPosition() + pistonOffset_ = " << pistonPosition() + pistonOffset_ 
                    << ", minZValve= " << minZValve << endl;
            */
            
            if(newPoints[pointi].z() < pistonPosition() + pistonOffset_)
            {
                //Info << "z1 pre = " <<  newPoints[pointi].z() << endl;
                newPoints[pointi].z() += engTime().pistonDisplacement().value();
                //Info << "z1 post = " <<  newPoints[pointi].z() << endl;
            }
            
            if
            (
                newPoints[pointi].z() >=  pistonPosition() + pistonOffset_
                &&
                newPoints[pointi].z() <  minZValve
            )
            {
                //Info << "z2 pre = " <<  newPoints[pointi].z() << endl;
                newPoints[pointi].z() += engTime().pistonDisplacement().value() * (minZValve-newPoints[pointi].z()) / (minZValve-(pistonPosition() + pistonOffset_));
                //Info << "z2 post = " <<  newPoints[pointi].z() << endl;
            }

        }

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
            
            Info << "moving mesh points" << endl;
            movePoints(newPoints);

            if (absolutePhi)
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            Info << "moving mesh points no phi" << endl;
            movePoints(newPoints);
        }


        setVirtualPositions();

    }
    
    Info << "max mesh phi = " << max(phi()).value() << ", min mesh phi = " << min(phi()).value() << endl;

    return false;
}
