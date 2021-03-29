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
//#include "engineTime.H"
#include "crankConRod.H"
#include "MeshedSurfaces.H"

//fioccmar
#include "graph.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;
using namespace Foam::constant::mathematical;

static scalar convertToMeters;

enum movingPatches
{
    INTAKE,
    EXHAUST,
    PISTON
};

// fioccmar
// Function for the displacement of the valves.
scalar displacement(scalar theta, graph name)
{

    //monto: fix out-of-bounds
    while (theta > max(name.x()))
    {
        theta -= 720.0;
    } 
    
    return interpolateXY
    (
        theta,
        name.x(),
        name.y()
    );
};


vector calcPatchNormal
(
    triSurface combinedSurf,
    const word patchName
)
{
    //store Points of the base STL mesh (closed valves)
    pointField oldPoints(combinedSurf.points());

    // implicit conversion from triSurface to faceList (see class
    // primitivePatch)
    List<labelledTri> labelledCombSurf(combinedSurf);

    vector patchNormal(vector::zero);

    label regionN=-1;

    for(label patchI=0; patchI<combinedSurf.patches().size(); patchI++)
    {
        if
        (
            combinedSurf.patches()[patchI].name()==patchName

        )
        {
            // calculate region number to extract points to calculate normals
            regionN = patchI;
        }
    }

    // check
    if(regionN == -1)
    {
        FatalErrorIn("calculateSurfaceNormals:")
        << "Cannot find patch " << patchName
            << " to calculate normals. "
            << "It should be present and of non-zero size." << endl
            << "Valid patches are " << combinedSurf.patches() << endl
            << exit(FatalError);
    }

    label nVec=0;

    // calculate face normal
    forAll(labelledCombSurf, i)
    {
        if(labelledCombSurf[i].region() == regionN)
        {
            patchNormal +=
            labelledCombSurf[i].normal(oldPoints)
           /(
                mag(labelledCombSurf[i].normal(oldPoints))+SMALL
            ); //fioccmar +SMALL
            nVec++;
        }
    }
    
    patchNormal/=scalar(nVec);

    Info << " - Vector normal to patch " << patchName
        << " is: " << patchNormal << endl;

    return patchNormal;
}



// Main program:

int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "addDictOption.H"
    #include "setRootCase.H"

    //#include "createEngineTime.H"
    #include "createCrankConRodEngineTime.H"

    const word dictName("createEngineSTLDict");
    #include "setSystemRunTimeDictionaryIO.H"

    //- read dictionary
    #include "readCreateEngineSTLDict.H"

    combinedSurf = runTime.rootPath()/runTime.caseName()/runTime.caseConstant()/"triSurface"/outFileName;

    //store Points of the base STL mesh (closed valves)
    pointField oldPoints(combinedSurf.points());

    // implicit conversion from triSurface to faceList (see class
    // primitivePatch)
    List<labelledTri> labelledCombSurf(combinedSurf);

    #include "calculateSurfaceNormals.H"

    //#include "rotateAndScaleSTL.H"  //fioccmar //

    //- move valves STL if activated
    if(moveSTLpoints)
    {
        #include "moveSTLpoints.H"
    };
    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
