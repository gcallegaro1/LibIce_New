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
    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

Application
    magU

Description
    Calculates and writes the scalar magnitude of the gradient of the velocity
    field U for each time

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OFstream.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    //argList::validOptions.insert("theta", "current angle");

    #include "addTimeOptions.H"
    #include "setRootCase.H"

    #include "createTime.H"



    //scalar curTheta =
    //readScalar(IStringStream(args.options()["theta"])());

    //curTheta = curTheta*constant::mathematical::pi/180.0;

    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    dictionary meshParametersDict(engineGeometry.subDict("meshParameters"));

    word backgroundMeshType = "separatedIntakeExhaust";

    if(meshParametersDict.found("backgroundMeshType"))
    {
        backgroundMeshType = word(meshParametersDict.lookup("backgroundMeshType"));
    }

    if(! (backgroundMeshType == "separatedIntakeExhaust" || backgroundMeshType == "singleBlock" ) )
    {
        FatalErrorIn("Unknown backgroundMeshType") << backgroundMeshType << abort(FatalError);
    }

    scalar rRotor = dimensionedScalar(engineGeometry.lookup("rotorRadius")).value();
    scalar ecc = dimensionedScalar(engineGeometry.lookup("eccentricity")).value();
    scalar clearance = dimensionedScalar(engineGeometry.lookup("clearance")).value();
    scalar thickness = dimensionedScalar(engineGeometry.lookup("thickness")).value();
    scalar y0Stator = readScalar(meshParametersDict.lookup("y0Stator"));

    scalar thetaIntakeDeg = readScalar(meshParametersDict.lookup("thetaIntakeDeg"));
    scalar thetaExhaustDeg = readScalar(meshParametersDict.lookup("thetaExhaustDeg"));

    scalar thetaIntake = constant::mathematical::pi*thetaIntakeDeg/180.0;
    scalar thetaExhaust = constant::mathematical::pi*thetaExhaustDeg/180.0;

    if(backgroundMeshType == "separatedIntakeExhaust")
    {

        Info << "generating blockMeshDict for separated intake and exhaust pipes" << endl;

        #include "readGeometryAndMeshData.H"
        #include "createAddressing.H"
        #include "createIntake.H"
        #include "createExhaust.H"
        #include "createSparks.H"
        #include "writeMeshFiles.H"

    }
    else if(backgroundMeshType == "singleBlock")
    {

        Info << "generating blockMeshDict for single block" << endl;

        #include "readGeometryAndMeshDataSingleBlock.H"
        #include "createAddressingSingleBlock.H"
        #include "createSingleBlock.H"
        #include "writeMeshFilesSingleBlock.H"

    }

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
