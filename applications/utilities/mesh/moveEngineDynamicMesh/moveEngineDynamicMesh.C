/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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

Application
    moveDynamicMesh

Description
    Mesh motion and topological mesh changes utility.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "OFstream.H"
//#include "IFstream.H"
#include "velocityLaplacianFvMotionSolver.H"
#include "zeroGradientFvPatchFields.H"
#include "faceSet.H"
#include "cellSet.H"

#include "polyMesh.H"
#include "polyMeshTools.H"
#include "unitConversion.H"
#include "syncTools.H"

#include "crankConRod.H"

using namespace Foam;

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::polyMesh::checkFaceOrthogonality
(
    const vectorField& fAreas,
    const vectorField& cellCtrs,
    const bool report,
    const bool detailedReport,
    labelHashSet* setPtr
) const
{
    const labelList& own = faceOwner();
    const labelList& nei = faceNeighbour();

    // Calculate orthogonality for all internal and coupled boundary faces
    // (1 for uncoupled boundary faces)
    tmp<scalarField> tortho = polyMeshTools::faceOrthogonality
    (
        *this,
        fAreas,
        cellCtrs
    );
    const scalarField& ortho = tortho();

    // Severe nonorthogonality threshold
    const scalar severeNonorthogonalityThreshold =
    ::cos(degToRad(primitiveMesh::nonOrthThreshold_));

    scalar minDDotS = GREAT;
    scalar sumDDotS = 0.0;
    label nSummed = 0;
    label severeNonOrth = 0;

    // Statistics only for internal and masters of coupled faces
    PackedBoolList isMasterFace(syncTools::getInternalOrMasterFaces(*this));

    forAll(ortho, faceI)
    {
        if (ortho[faceI] < severeNonorthogonalityThreshold)
        {
            if (ortho[faceI] > SMALL)
            {
                if (setPtr)
                {
                    setPtr->insert(faceI);
                }

                severeNonOrth++;
            }
        }

        if (isMasterFace[faceI])
        {
            minDDotS = min(minDDotS, ortho[faceI]);
            sumDDotS += ortho[faceI];
            nSummed++;
        }
    }

    reduce(minDDotS, minOp<scalar>());
    reduce(sumDDotS, sumOp<scalar>());
    reduce(nSummed, sumOp<label>());
    reduce(severeNonOrth, sumOp<label>());

    if (debug || report)
    {
        if (nSummed > 0)
        {
            if (debug || report)
            {
                Info<< "    Mesh non-orthogonality Max: "
                    << radToDeg(::acos(minDDotS))
                    << " average: " << radToDeg(::acos(sumDDotS/nSummed))
                    << endl;
            }
        }

        if (severeNonOrth > 0)
        {
            Info<< "   *Number of severely non-orthogonal faces: "
                << severeNonOrth << "." << endl;
            return true;
        }
    }

    if (debug || report)
    {
        Info<< "    Non-orthogonality check OK." << endl;
    }

    return false;

}


bool Foam::primitiveMesh::checkClosedCells
(
    const vectorField& faceAreas,
    const scalarField& cellVolumes,
    const bool report,
    labelHashSet* setPtr,
    labelHashSet* aspectSetPtr,
    const Vector<label>& meshD
) const
{
    if (debug)
    {
        Info<< "bool primitiveMesh::checkClosedCells("
            << "const bool, labelHashSet*, labelHashSet*"
            << ", const Vector<label>&) const: "
            << "checking whether cells are closed" << endl;
    }

    // Check that all cells labels are valid
    const cellList& c = cells();

    label nErrorClosed = 0;

    forAll(c, cI)
    {
        const cell& curCell = c[cI];

        if (min(curCell) < 0 || max(curCell) > nFaces())
        {
            if (setPtr)
            {
                setPtr->insert(cI);
            }

            nErrorClosed++;
        }
    }

    if (nErrorClosed > 0)
    {
        if (debug || report)
        {
            Info<< " ***Cells with invalid face labels found, number of cells "
                << nErrorClosed << endl;
        }

        return true;
    }

    scalarField openness;
    scalarField aspectRatio;
    primitiveMeshTools::cellClosedness
    (
        *this,
        meshD,
        faceAreas,
        cellVolumes,
        openness,
        aspectRatio
    );

    label nOpen = 0;
    scalar maxOpennessCell = max(openness);
    label nAspect = 0;
    scalar maxAspectRatio = max(aspectRatio);

    // Check the sums
    forAll(openness, cellI)
    {
        if (openness[cellI] > closedThreshold_)
        {
            if (setPtr)
            {
                setPtr->insert(cellI);
            }

            nOpen++;
        }

        if (aspectRatio[cellI] > aspectThreshold_)
        {
            if (aspectSetPtr)
            {
                aspectSetPtr->insert(cellI);
            }

            nAspect++;
        }
    }

    reduce(nOpen, sumOp<label>());
    reduce(maxOpennessCell, maxOp<scalar>());

    reduce(nAspect, sumOp<label>());
    reduce(maxAspectRatio, maxOp<scalar>());

    if (nOpen > 0)
    {
        if (debug || report)
        {
            Info<< " ***Open cells found, max cell openness: "
                << maxOpennessCell << ", number of open cells " << nOpen
                << endl;
        }

        return true;
    }

    if (nAspect > 0)
    {
        if (debug || report)
        {
            Info<< " ***High aspect ratio cells found, Max aspect ratio: "
                << maxAspectRatio
                << ", number of cells " << nAspect
                << endl;
        }

        return true;
    }

    if (debug || report)
    {
        Info<< "    Max cell openness = " << maxOpennessCell << " OK." << nl
            << "    Max aspect ratio = " << maxAspectRatio << " OK."
            << endl;
    }

    return false;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

    #include "addArgsOptions.H"
    #include "setRootCase.H"

    #include "createEngineTime.H"
    #include "readAdditionalOptions.H"
    #include "createEngineDynamicMesh.H"
    #include "setOptions.H"

    scalar validMeshAngle = 0;
    std::fstream tempFileName;
    tempFileName.open ("moveOutput.txt",std::fstream::out | std::fstream::trunc);

    //scalarField maxNO ;//= 65;
    scalar maxNO = readScalar(runTime.engineDict().lookup("maxNonOrtho"));
    //scalar maxNO = runTime.engineDict().lookupOrDefault<scalar>("maxNonOrtho",90);
    mesh.setNonOrthThreshold(maxNO);
    Info << nl<< "max nonOrthogonality: " << maxNO  << endl;

    label maxWO = runTime.engineDict().lookupOrDefault("maxNumberOfWrongOriented",0);
    Info << nl<< "max number of wrong oriented faces: " << maxWO  << endl;

    scalar maxAR = runTime.engineDict().lookupOrDefault<scalar>("maxAspectRatio",1000);
    mesh.setAspectThreshold(maxAR);
    Info<< "max aspectRatio: " << maxAR << endl;

    scalar maxSK = runTime.engineDict().lookupOrDefault<scalar>("maxSkewness",100);
    mesh.setSkewThreshold(maxSK);
    Info<< "max skewness: " << maxSK << nl << endl;


    scalar maxCA = readScalar(runTime.engineDict().lookup("maxMeshValidity"));
    maxCA = runTime.theta() + maxCA;

    Switch checkValidityWithPistonAndValveDisplacement(runTime.engineDict().lookupOrDefault("checkValidityWithPistonAndValveDisplacement",false));

    scalar absPistonCoeff = GREAT;
    scalar absValveCoeff = GREAT;
    //scalar relPistonCoeff = GREAT;
    //scalar relValveCoeff = GREAT;
    //scalar minValidity = maxCA;

    if(checkValidityWithPistonAndValveDisplacement)
    {

        Info << "Mesh validity will be verified with piston and valve motion" << endl;

        absPistonCoeff = readScalar(runTime.engineDict().lookup("absPistonCoeff"));
        absValveCoeff = readScalar(runTime.engineDict().lookup("absValveCoeff"));
        //relPistonCoeff = readScalar(runTime.engineDict().lookup("relPistonCoeff"));
        //relValveCoeff = readScalar(runTime.engineDict().lookup("relValveCoeff"));
        //minValidity = readScalar(runTime.engineDict().lookup("minValidity"));
    }

    scalar pistonPos0 = runTime.pistonPosition(runTime.theta());
    dimensionedScalar strokeDim = runTime.engineDict().lookup("stroke");
    scalar stroke = strokeDim.value();

    scalarField curValvesLift0 = mesh.curValvesLift();
    scalarField maxValvesLift = mesh.maxValvesLift();

    for (runTime++; !runTime.end() && runTime.theta()<maxCA; runTime++)
    {
        Info<< "Time = " << runTime.timeName() << endl;

        Info << "Piston position = " << runTime.pistonPosition(runTime.theta()) << ", pistonPosition0 = " << pistonPos0 << endl;

        mesh.update();
        runTime.write();

        scalar curPistonPosition = runTime.pistonPosition(runTime.theta());
        scalar deltaPistonPosition = mag(curPistonPosition-pistonPos0);

        if(deltaPistonPosition > absPistonCoeff*stroke)
        {
            Info << "Piston displacement exceeded " << absPistonCoeff << "*" << stroke*1e3 << " mm" << endl;
            break;
        }
        else
        {
            Info << "Piston relative displacement : " << deltaPistonPosition*1e3 <<  " mm, max displacement : " << absPistonCoeff*stroke*1e3 << " mm" << endl;
        }


        scalarField curValvesLift = mesh.curValvesLift();

        bool isValveDisplExceeded = false;
        forAll(curValvesLift, cvi)
        {
            Info << "Valve " << cvi << ", lift = " << curValvesLift[cvi] << endl;
            scalar deltaValve = mag(curValvesLift[cvi] - curValvesLift0[cvi]);
            if(deltaValve > absValveCoeff*maxValvesLift[cvi])
            {
                Info << "Valve " << cvi <<  " displacement exceeded " << absValveCoeff << "*" << maxValvesLift[cvi]*1e3 << " mm" << endl;
                isValveDisplExceeded = true;
            }
            else
            {
                Info << "Valve : " << cvi << " relative displacement : " << deltaValve*1e3 <<  " mm, max displacement : " << absValveCoeff*maxValvesLift[cvi]*1e3 << " mm" << endl;
            }
        }

        if(isValveDisplExceeded)
        {
            break;
        }

        {
            faceSet faces(mesh, "nonOrthoFaces", mesh.nFaces()/100+1);
            mesh.checkFaceOrthogonality(true, &faces);
            label nFaces = returnReduce(faces.size(), sumOp<label>());
            if (nFaces > 0)
            {
                Info<< "max nonOrthogonality has exceeded the reference value!" << endl;
                break;
            }
        }

        {
            faceSet faces(mesh, "wrongOrientedFaces", mesh.nFaces()/100+1);
            if (mesh.checkFacePyramids(true, -SMALL, &faces))
            {
                label nFaces = returnReduce(faces.size(), sumOp<label>());
                //if (nFaces > 0)
                if (nFaces > maxWO)
                {
                    Info<< "wrongOriented errors!" << endl;
                    break;
                }
            }
        }

        cellSet cells(mesh, "nonClosedCells", mesh.nCells()/100+1);
        cellSet aspectCells(mesh, "highAspectRatioCells", mesh.nCells()/100+1);

        if (mesh.checkClosedCells(true, &cells, &aspectCells, mesh.geometricD()))
        {

            {
                label nNonClosed = returnReduce(cells.size(), sumOp<label>());
                if (nNonClosed > 0)
                {
                    Info<< " nonClosed errors!" << endl;
                    break;
                }
            }

            label nHighAspect = returnReduce(aspectCells.size(), sumOp<label>());
            if (nHighAspect > 0)
            {
                Info<< "max aspectRatio has exceeded the reference value!" << endl;
                break;
            }
        }

        /*{
          faceSet faces(mesh, "skewFaces", mesh.nFaces()/100+1);
          if (mesh.checkFaceSkewness(true, &faces))
          {

          label nFaces = returnReduce(faces.size(), sumOp<label>());

          if (nFaces > 0)
          {
          Info<< "max skewness has exceeded the reference value!" << endl;
          break;
          }
          }
          }*/

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    validMeshAngle = runTime.theta()-runTime.deltaTheta();
    Info<< "last valid mesh at angle: " << validMeshAngle << endl;
    tempFileName << validMeshAngle <<" " << "\n" ;
    tempFileName.close();

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
