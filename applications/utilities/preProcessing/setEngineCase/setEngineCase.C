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

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"
#include "entry.H"
#include "primitiveEntry.H"
#include "stringListOps.H"
#include "regIOobject.H"
#include "TimeFunction1.H"
#include "dictionaryEntry.H"
#include "primitiveEntry.H"
#include "Table.H" 
#include "linearInterpolationWeights.H"
#include "Function1.H"

#include <sys/types.h>
#include <sys/stat.h>
#include <iostream>
#include <string>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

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

scalar degToRad(const scalar deg) 
{
    return constant::mathematical::pi*deg/180.0;
}

scalar pistonPosition
(
    scalar theta,
    scalar stroke,
    scalar conRodLength,
    scalar pinOffset
) 
{

    scalar lambda = stroke/2.0/conRodLength;
    scalar delta = pinOffset/conRodLength;
    
    return
    (        
        (
            stroke/2.0
            *
            (
                (1.0 + 1.0/lambda)
                *
                ::sqrt
                (
                    1.0 - sqr
                        (
                            delta
                            /
                            (1.0 + lambda)
                        )
                )
                -
                ::cos
                (
                    degToRad(theta)
                )
                - (1.0 / lambda)
                *
                ::sqrt
                (
                    1.0
                    -
                    sqr
                    (
                        lambda*::sin(degToRad(theta))
                        -delta
                    )
                )
            )
        )
     );

}



int main(int argc, char *argv[])
{


    timeSelector::addOptions();

    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );

    argList::addBoolOption
    (
        "clean",
        "remove the case directory"
    );

    argList::validArgs.append("dict");
    argList args(argc, argv);

    const bool removeCases = args.optionFound("clean");

    const fileName controlFileName = args[1];

    const bool test = args.optionFound("test");

    if(test)
    {
        Info << "the utility will be run in TEST mode" << endl;
    }

    IFstream controlFile(controlFileName);

    if (!controlFile.good())
    {
        FatalErrorIn(args.executable())
            << "Cannot read file " << controlFileName
            << exit(FatalError);
    }

    dictionary engineSetup(controlFile);

    wordList logFileNames(0);

    #include "createNewCase.H"
    #include "setEngineGeometry.H"
    #include "moveMesh.H"

    #include "setSimulationControls.H"
    #include "setSprayModels.H"

    #include "setComposition.H"      
   

    #include "setFlow.H"

    
    // added option to remove log files
    
    if(purgeLogFiles)
    {
        forAll(logFileNames, i)
        {
            Info << "removing file " << logFileNames[i] << endl;
            string rmLog = "rm " + logFileNames[i];
            system(rmLog); 
        }
    }

    Info<< "End\n" << endl;


    return 0;
}


// ************************************************************************* //
