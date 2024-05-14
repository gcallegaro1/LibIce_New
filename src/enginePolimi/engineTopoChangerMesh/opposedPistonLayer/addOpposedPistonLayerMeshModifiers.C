/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2005-2007 Tommaso Lucchini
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

*/
// ------------------------------------------------------------------------- //

#include "opposedPistonLayer.H"
#include "slidingInterface.H"
#include "layerAdditionRemoval.H"
#include "surfaceFields.H"
#include "pointSet.H"
#include "faceSet.H"
#include "SortableList.H"


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::opposedPistonLayer::addMeshZones()
{

    // Add the zones and mesh modifiers to operate piston motion

    if
    (
        pointZones().size() > 0
     || faceZones().size() > 0
     || cellZones().size() > 0
    )
    {

        Info<< "void opposedPistonLayer::addZones() : "
            << "Zones already present.  Skipping."
            << endl;

        checkAndCalculate();

        setVirtualPistonPosition();

        return;
    }

    checkAndCalculate();

    Info<< "Time = " << engTime().theta() << endl
        << "Adding zones to the engine mesh" << endl;

    //fz = 2: faces where layer are added/removed for each piston
    //pz = 3: points below the virtual piston 1 and piston 2 faces and head points

    DynamicList<pointZone*> pz(3);
    DynamicList<faceZone*> fz(2);
    DynamicList<cellZone*> cz(0);

    label nPointZones = 0;
    label nFaceZones = 0;

#   include "addOpposedPistonLayerFaces.H"

    {

        pointSet headPointSet(*this, headPointsSetName_);

        Info << "Number of head points = " << headPointSet.size() << endl;
        pz.setSize(nPointZones+1);
        pz[nPointZones] =
            new pointZone
            (
                "headPoints",
                headPointSet.toc(),
                nPointZones,
                pointZones()
            );

        nPointZones++;
        
    }

    // Add piston 1 layer addition/removal
    if (piston1().patchID().active())
    {
    
        Info << "adding piston1 points" << endl;

        pointSet movingPiston1Points(*this, piston1().pistonPointSetName());

        pz.setSize(nPointZones+1);
        pz[nPointZones] =
            new pointZone
            (
                "piston1Points",
                movingPiston1Points.toc(),
                nPointZones,
                pointZones()
            );

        nPointZones++;

    }
    
    // Add piston 2 layer addition/removal
    if (piston2().patchID().active())
    {

        pointSet movingPiston2Points(*this, piston2().pistonPointSetName());

        pz.setSize(nPointZones+1);
        pz[nPointZones] =
            new pointZone
            (
                "piston2Points",
                movingPiston2Points.toc(),
                nPointZones,
                pointZones()
            );

        nPointZones++;

    }

    Info<< "Adding " << nPointZones << " point and "
        << nFaceZones << " face zones" << endl;

    Info << "pz = " << nPointZones << endl;
    pz.setSize(nPointZones);
    Info << "fz" << endl;
    fz.setSize(nFaceZones);
    Info << "addz" << endl;
    addZones(pz, fz, cz);

    write();

}

void Foam::opposedPistonLayer::addMeshModifiers()
{

    Pout << "adding mesh modifiers" << endl;

    if(topoChanger_.size() > 0)
    {
        
        Pout << "topoChanger size = " << topoChanger_.size() << endl;

        Info<< "void flatLayerAR::addZones() : "
            << "Mesh modifiers already present.  Skipping."
            << endl;

        setVirtualPistonPosition();
        checkAndCalculate();

        return;

    }


    List<polyMeshModifier*> tm(2);
    label nMods = 0;

    // Add piston layer addition
    Info << "Adding Layer Addition/Removal Mesh Modifier" << endl;

#   include "addOpposedPistonLayerAdditionRemovalMeshModifier.H"

    Info << "added" << endl;

    topoChanger_.writeOpt() = IOobject::AUTO_WRITE;
    topoChanger_.write();

    Info << "write" << endl;

    write();

    Info << "addposition" << endl;

    // Calculating the virtual piston position
    setVirtualPistonPosition();

    Info << "virtualPiston1Position = " << virtualPiston1Position() << endl;
    Info << "piston 1 position = " << piston1Position() << endl;
    
    Info << "virtualPiston2Position = " << virtualPiston2Position() << endl;
    Info << "piston 2 position = " << piston2Position() << endl;
}

void Foam::opposedPistonLayer::addZonesAndModifiers()
{
//    Pout << "add mesh zones" << endl;
    addMeshZones();
//    Pout << "add mesh modifiers" << endl;
    addMeshModifiers();
}



// ************************************************************************* //
