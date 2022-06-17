/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2009 OpenCFD Ltd.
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

#include "simpleSplitCycleEngineMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcMeshPhi.H"
#include "surfaceInterpolate.H"
#include "pointSet.H"
#include "faceSet.H"
#include "cellSet.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

void simpleSplitCycleEngineMesh::addMeshZones()
{

    if
    (
        pointZones().size() > 0
     || faceZones().size() > 0
     || cellZones().size() > 0
    )
    {

        Info<< "void pistonLayer::addZones() : "
            << "Zones already present.  Skipping."
            << endl;

        return;
    }

    Info<< "Time = " << engTime().theta() << endl
        << "Adding zones to the engine mesh" << endl;

    //fz = 1: faces where layer are added/removed
    //pz = 2: points below the virtual piston faces and head points


    DynamicList<pointZone*> pz(2);
    DynamicList<faceZone*> fz(0);
    DynamicList<cellZone*> cz(2);

    label nPointZones = 0;
    label nCellZones = 0;

    {

        pointSet movingPistonPoints(*this, pistonPointSetName_);

        pz[nPointZones] =
            new pointZone
            (
                "pistonPoints",
                movingPistonPoints.toc(),
                nPointZones,
                pointZones()
            );

        nPointZones++;

        pointSet movingPistonCPoints(*this, pistonCPointSetName_);

        pz[nPointZones] =
            new pointZone
            (
                "pistonPointsC",
                movingPistonCPoints.toc(),
                nPointZones,
                pointZones()
            );

        nPointZones++;

    }

    {

        cellSet movingPistonCells(*this, pistonCellSetName_);

        cz[nCellZones] =
            new cellZone
            (
                "pistonCells",
                movingPistonCells.toc(),
                nCellZones,
                cellZones()
            );

        nCellZones++;

        cellSet movingPistonCCells(*this, pistonCCellSetName_);

        cz[nCellZones] =
            new cellZone
            (
                "pistonCCells",
                movingPistonCCells.toc(),
                nCellZones,
                cellZones()
            );

        nCellZones++;

    }

    Info<< "Adding " << nPointZones << " point and "
        << nCellZones << " cell zones" << endl;

    Info << "pz = " << nPointZones << endl;
    pz.setSize(nPointZones);
    Info << "cz" << endl;
    cz.setSize(nCellZones);
    Info << "addz" << endl;
    addZones(pz, fz, cz);

    write();

}


}