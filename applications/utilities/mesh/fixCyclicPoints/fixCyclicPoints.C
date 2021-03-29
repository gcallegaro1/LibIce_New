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
#include "fvCFD.H"
#include "cyclicFvPatch.H"
#include "argList.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "OFstream.H"
#include "velocityLaplacianFvMotionSolver.H"
#include "zeroGradientFvPatchFields.H"
#include "symmetryFvPatch.H"
using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

#   include "addArgsOptions.H"

#   include "setRootCase.H"
#   include "createEngineTime.H"

#   include "createEngineDynamicMesh.H"

    word masterPatch(runTime.engineDict().lookup("masterPatch"));
    word slavePatch(runTime.engineDict().lookup("slavePatch"));

    label nFaces = 0;

    forAll(mesh.boundary(), patchi)
    {
        if(isA<symmetryFvPatch>(mesh.boundary()[patchi]))
        {
            
            forAll(mesh.boundary()[patchi], facei)
            {
                
                vector normTheor = -mesh.boundary()[patchi].Cf()[facei] + vector(0, 0, mesh.boundary()[patchi].Cf()[facei].z());
                
                normTheor /= mag(normTheor); 
            
                Info << "Sf = " << mesh.boundary()[patchi].nf()()[facei] << ", normTheor = " <<  normTheor  << ", diff = " << mag(mesh.boundary()[patchi].nf()()[facei] - normTheor) << endl;            
                
                
                
            }
                
        }
    }


    {

        pointField newPoints = mesh.points();

        label slaveIndex = mesh.boundary().findPatchID(slavePatch); 
        label masterIndex = mesh.boundary().findPatchID(masterPatch); 
        
//        Info << "slavePoints = " << mesh.boundaryMesh()[slaveIndex].boundaryPoints();
//        Info << "masterPoints = " << mesh.boundaryMesh()[masterIndex].boundaryPoints();
        
        labelList slavePoints(mesh.boundaryMesh()[slaveIndex].meshPoints());
        labelList masterPoints(mesh.boundaryMesh()[masterIndex].meshPoints());
        
        Info << "slavePoints = " << slavePoints << endl;
        Info << "masterPoints = " << masterPoints << endl;
        
        labelList closestSlavePoints(slavePoints.size(), -1);
        
        forAll(slavePoints, kk)
        {
            scalar minDist = GREAT;
            point pSlave = mesh.points()[slavePoints[kk]];
            
//            Info << "pSlave = " << pSlave << endl;
            
            point closestPoint(vector::zero);
            
            forAll(masterPoints, jj)
            {
                point pMaster = mesh.points()[masterPoints[jj]];
                pMaster.y() *= -1.0;
                

                scalar curDist = mag(pSlave - pMaster);
//                Info << "pMaster = " << pMaster << ", curDist = " << curDist << ", minDist = " << minDist << endl;                

                if(curDist < minDist)
                {
                    minDist = curDist;
                    closestSlavePoints[kk] = masterPoints[jj];
                    closestPoint = pMaster;
                }
            }
            
//            Info << "point = " << pSlave << ", closest is = " << mesh.points()[closestSlavePoints[kk]] << endl;
                        
        }
        
//        forAll(newPoints, pointI)
        forAll(closestSlavePoints, kk)
        {
            point p = newPoints[closestSlavePoints[kk]];
            p.y() *= -1;
            newPoints[slavePoints[kk]] = p;
        }
        
        mesh.movePoints(newPoints);
        mesh.write();
        
//        Info << "masterPoints = " << masterPoints << endl;
        
        
//        Info << "addressing = " <<  mesh.boundaryMesh()

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
