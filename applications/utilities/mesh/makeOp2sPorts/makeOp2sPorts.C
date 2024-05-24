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

#include <sys/types.h>
#include <sys/stat.h>
#include <iostream>
#include <string>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

bool fileExist(string fileName)
{

    struct stat   buffer;

    //Info << "fileName = " << fileName << endl;
    Info << "fileName str = " << fileName.c_str() << endl;

    return (stat (fileName.c_str(), &buffer) == 0);


}

bool dirExist(word dirName)
{
    struct stat statbuf;

    string dirNameString(dirName);

    if (stat(dirNameString.c_str(), &statbuf) != -1)
    {
        if (S_ISDIR(statbuf.st_mode))
        {
            return true;
        }
        else
        {
            return false;
        }
    }
    else
    {
        return false;
    }

    return true;
}

label runCommand(const string& cmd, const bool& test, const bool& endScript=true)
{

    if(test)
    {

        Info << "TEST running " << cmd << endl;
        return 0;

    }
    else
    {

        Info << "Running " << cmd << endl;
        label kk = system(cmd);

        if(endScript && kk != 0)
        {
            Foam::FatalError << "Error running\n" << cmd << "\nAborted" << Foam::abort(Foam::FatalError) << endl;
        }

        return kk;

    }

}

int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "clean",
        "remove the case directory"
    );

    #include "addTimeOptions.H"
    #include "setRootCase.H"

    const bool removeCase = args.optionFound("clean");


    #include "createTime.H"

    #include "readGeometryAndMeshData.H"

    #include "topology.H"

    #include "createIntakePoints.H"

    #include "createNozzles.H"

    #include "createOp2sCylinderMesh.H"

    #include "refineMesh.H"

    #include "createAMIBaffles.H"


    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
