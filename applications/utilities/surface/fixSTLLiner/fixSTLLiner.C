/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.


\*---------------------------------------------------------------------------*/
#include "argList.H"
#include "fileName.H"
#include "triSurface.H"
#include "OFstream.H"
#include "IFstream.H"
#include "triFace.H"
#include "triFaceList.H"
#include "Switch.H"
#include "mathematicalConstants.H"
#include "MeshedSurfaces.H"
//fioccmar
#include "graph.H"
#include "interpolateXY.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;
using namespace Foam::constant::mathematical;

// Main program:

int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::validOptions.clear();
    argList::validArgs.append("surfaceFile");

    argList::validArgs.append("cylinder radius");

    argList::validArgs.append("output surfaceFile");
    argList args(argc, argv);

    triSurface surfOrg(args[1]);
    scalar cylRad = args.argRead<scalar>(2);

    //store Points of the base STL mesh (closed valves)
    pointField oldPoints(surfOrg.points());

    vector pistonCenter(vector::zero);
    scalar pistonArea = 0.0;

    vector linerCenter(vector::zero);
    scalar linerArea = 0.0;

    const geometricSurfacePatchList& patches = surfOrg.patches();

    pointField surfOrgPoints = surfOrg.points();
    label linerIndex = -1;
    label pistonIndex = -1;

    forAll(patches, patchi)
    {
        const geometricSurfacePatch& pp = patches[patchi];

        word patchName = pp.name();

        forAll(surfOrg, faceI)
        {
            const labelledTri& f = surfOrg[faceI];

            if (f.region() == patchi && patchName == "piston")
            {
                pistonIndex = patchi;
                pistonCenter += f.centre(surfOrgPoints)*f.mag(surfOrgPoints);
                pistonArea += f.mag(surfOrgPoints);
            }

            if (f.region() == patchi && patchName == "liner")
            {
                linerIndex = patchi;
                linerCenter += f.centre(surfOrgPoints)*f.mag(surfOrgPoints);
                linerArea += f.mag(surfOrgPoints);
            }

        }

    }

    pistonCenter /= pistonArea;
    Info << "pistonCenter = " << pistonCenter << endl;

    linerCenter /= linerArea;
    Info << "linerCenter = " << pistonCenter << endl;

    pointField newPoints = surfOrgPoints;
    boolList moved(newPoints.size(), false);
    forAll(patches, patchi)
    {
        const geometricSurfacePatch& pp = patches[patchi];

        word patchName = pp.name();

        forAll(surfOrg, faceI)
        {
            const labelledTri& f = surfOrg[faceI];

            if (f.region() == patchi && patchName == "liner")
            {
                forAll(f, pointi)
                {
                    label curPoint = f[pointi];
                    vector r(surfOrgPoints[curPoint].x()-pistonCenter.x(), surfOrgPoints[curPoint].y()-pistonCenter.y(), 0);
                    vector unit = r/mag(r);
                    vector cylRadVec = cylRad*unit;
                    vector displ = vector(cylRadVec.x(), cylRadVec.y(), 0) - r;
                    if(!moved[curPoint])
                    {
                        moved[curPoint] = true;
                        newPoints[curPoint] += displ;
                    }
                }
            }

        }

    }

    triSurface surfFix(surfOrg);
    surfFix.movePoints(newPoints);
    surfFix.write(args[3]);

    return 0;
}


// ************************************************************************* //
