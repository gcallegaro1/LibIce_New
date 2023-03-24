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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    argList::validOptions.insert("theta", "current angle");

    #include "addTimeOptions.H"
    #include "setRootCase.H"

    #include "createTime.H"

    #include "readGeometryAndMeshData.H"


    scalar curTheta = readScalar(IStringStream(args.options()["theta"])());

    curTheta = curTheta*constant::mathematical::pi/180.0;
    //curTheta = 3.0*curTheta;

    #include "createStatorPoints1.H"
    #include "createRotorPoints1.H"
    #include "createStatorPoints2.H"
    #include "createRotorPoints2.H"
    #include "createStatorPoints3.H"
    #include "createRotorPoints3.H"

    #include "writeMeshFiles1.H"
    #include "writeMeshFiles2.H"
    #include "writeMeshFiles3.H"

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
