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

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

#   include "setRootCase.H"
#   include "createEngineTime.H"
#   include "createEngineDynamicMesh.H"

    const word oldInstance = mesh.pointsInstance();

    scalar newCompressionRatio = readScalar(runTime.engineDict().lookup("newCompressionRatio"));
    scalar boreFraction = readScalar(runTime.engineDict().lookup("boreFraction"));
    dimensionedScalar stroke(runTime.engineDict().lookup("stroke"));

    scalar cylinderHeadIndex = mesh.boundaryMesh().findPatchID("cylinderHead");

    const fvPatch& cylHead = mesh.boundary()[cylinderHeadIndex];
    scalar cylinderHeadArea = 0.0;
    scalar totalArea = 0.0;    
    
    Info << "cylHead size = " << cylHead.size() << endl;
    forAll(cylHead, facei)
    {
        totalArea += cylHead.magSf()[facei]; 
//        Info << "areai = " << (cylHead.Sf()[facei] & vector(0, 0, 1)) << ", area = " <<  cylHead.Sf()[facei] << endl;
        cylinderHeadArea += cylHead.Sf()[facei] & vector(0, 0, 1);
//        Info << "totalArea = " << totalArea << ", cylHeadArea = " << cylinderHeadArea << endl;
    }

    Info << "cylinderHead area = " << cylinderHeadArea << ", sumArea = " << sum(cylHead.magSf()) << endl;

    scalar vTDC = gSum(mesh.V());
    scalar displacedVol = cylinderHeadArea * stroke.value();

    scalar compRatio = (vTDC+displacedVol)/vTDC;

    Info << "actual compression ratio = " << compRatio << endl;

    pointField points = mesh.points();

    label pistonIndex = mesh.boundaryMesh().findPatchID("piston");

    scalar maxZ =
    max
    (
                (mesh.boundary()[pistonIndex].patch().localPoints())
    ).z();

    scalar maxX =
    max
    (
                (mesh.boundary()[cylinderHeadIndex].patch().localPoints())
    ).x();

    scalar minZ = GREAT;

    forAll(points, i)
    {
        const point& p = points[i];
        scalar distance = ::sqrt(sqr(p.x()) + sqr(p.y()));
        if(distance > boreFraction * maxX)
        {
            if(p.z() < minZ)
            {
                minZ = p.z();
            }
        }
    }

    Info << "minZ = " << minZ << endl;
    Info << "maxX = " << maxX << endl;

    scalar hOld = maxZ - minZ;

    scalar vCrev = 0;

    forAll(mesh.C(), celli)
    {
        vector c = mesh.C()[celli];

        scalar distance = ::sqrt(sqr(c.x()) + sqr(c.y()));

        if
        (
            distance > boreFraction * maxX
            &&
            c.z() < maxZ
            &&
            c.z() > minZ
        )
        {
            vCrev += mesh.V()[celli];
        }

    }

    scalar Vcc = vTDC - vCrev;

    scalar sCrev = vCrev/hOld;

    Info << "vCrev = " << vCrev << ", hOld = " << hOld << ", sCrev = " << sCrev << endl;

    scalar vNew = (displacedVol + Vcc * (1.0 - newCompressionRatio))/(newCompressionRatio - 1.0);

    Info << "vNew = " << vNew << endl;

    scalar hNew = vNew/sCrev;

    scalar delta = hNew - hOld;
    Info << "hNew = " << hNew << ", delta = " << delta << endl;

    pointField newPoints = mesh.points();

    forAll(newPoints, pointI)
    {
        point& p = newPoints[pointI];

        scalar distance = ::sqrt(sqr(p.x()) + sqr(p.y()));
        if(distance > boreFraction * maxX)
        {
            if(p.z() < maxZ)
            {
                p.z() -= (p.z() - maxZ)/(minZ - maxZ) * delta;
            }
        }

    }

    mesh.movePoints(newPoints);

    mesh.setInstance(oldInstance);

    mesh.write();

    Info<< "End\n" << endl;


    return 0;
}


// ************************************************************************* //
