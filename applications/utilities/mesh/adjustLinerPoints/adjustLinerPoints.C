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
    Adjust the points of the liner in order to make it cylindrical.

\*---------------------------------------------------------------------------*/
#include "fvCFD.H"
#include "cyclicFvPatch.H"
#include "argList.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "OFstream.H"
#include "velocityLaplacianFvMotionSolver.H"
#include "zeroGradientFvPatchFields.H"
#include "cylindricalCS.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

#   include "addArgsOptions.H"

#   include "setRootCase.H"
#   include "createEngineTime.H"

#   include "createEngineDynamicMesh.H"


    pointField newPoints = mesh.points();

    label patchI = mesh.boundary().findPatchID("liner"); 
    labelList linerPoints(mesh.boundaryMesh()[patchI].meshPoints());
    
    dictionary dict(runTime.engineDict().subDict("adjustLinerPoints"));
    point origin(dict.lookup("origin"));
    point axis(dict.lookup("axis"));
    point dirn(dict.lookup("direction"));
    scalar R(readScalar(dict.lookup("R"))); 

    cylindricalCS cylCS("cylindrical", origin, axis, dirn);
    
    forAll(linerPoints, pI)
    {
        point p = mesh.points()[linerPoints[pI]];
        vector ROldCart = p-origin;
        //vector ROldCyl = globalToLocal(ROldCart);

        newPoints[linerPoints[pI]]=
            cylCS.globalPosition
            (
                vector
                (
                    R,
                    cylCS.localPosition(p).y(),
                    cylCS.localPosition(p).z()                    
                )
            );        
    }
    
    mesh.movePoints(newPoints);
    mesh.write();

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;
   

    Info<< "End\n" << endl;

    return 0;

}


// ************************************************************************* //
