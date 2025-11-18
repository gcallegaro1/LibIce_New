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

#include "auxiliaryFunctions.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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

    Switch decomposeCylinderMeshAtIVC(false); 

    #include "createNewCase.H"
    #include "setEngineGeometry.H"
    #include "moveMesh.H"

    #include "setSimulationControls.H"
    #include "setSprayModels.H"

    #include "setComposition.H"      
   

    #include "setFlow.H"
    
    // Set other dictionaries in directories constant and system
    #include "updateMiscDicts.H"

    if((nCores > 1) && decomposeCylinderMeshAtIVC)
    {
        Info << "Decomposing cylinder mesh at IVC" << endl;
        /*
        string decomposeCylinderMeshCmd = "decomposeCylinderMesh -case " + caseNamePath + " > " + caseNamePath+".decomposeCylinderMesh.log";
        logFileNames.append(caseNamePath+".decomposeCylinderMesh.log");
        runCommand(decomposeCylinderMeshCmd, test);
        
        string moveDecompositionCmd = "mv " + caseNamePath + "/constant/engineCylinderDecomposition " + caseNamePath + "/" + Foam::name(IVC);
        runCommand(moveDecompositionCmd, test);
        */
        //- Decompose the cylinder mesh at IVC directly in the case directory
        string decomposeCylinderMeshCmd = "decomposeCylinderMesh -case " + caseName + " > " + caseName+".decomposeCylinderMesh.log";
        logFileNames.append(caseName+".decomposeCylinderMesh.log");
        runCommand(decomposeCylinderMeshCmd, test);
        
        string moveDecompositionCmd = "mv " + caseName + "/constant/engineCylinderDecomposition " + caseName + "/" + Foam::name(IVC);
        runCommand(moveDecompositionCmd, test);
    }

    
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
