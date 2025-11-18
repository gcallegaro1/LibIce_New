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

#include "fvCFD.H"

#include "engineTime.H"
#include "crankConRod.H"
#include "engineTopoChangerMesh.H"
#include "OFstream.H"
#include "SortableList.H"
#include "zeroGradientFvPatchFields.H"
#include "cyclicPolyPatch.H"
#include "cyclicFvPatch.H"
#include "cyclicAMIPolyPatch.H"
#include "SortableList.H"
#include "timeSelector.H"

#include "enginePiston.H"

#include "auxFunctions.H"

#include <tuple>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

    argList::addBoolOption
    (
        "getEngineCylinderDecomposition",
        "get engineCylinderDecompositionFile from processorIndexing field"
    );

    #include "addTimeOptions.H"

    #include "setRootCase.H"
    #include "createEngineTime.H"

    // Get times list
    instantList Times = runTime.times();

    #include "checkTimeOptions.H"

    runTime.setTime(Times[startTime], startTime);

    #include "createEngineDynamicMesh.H"

    const bool getEngineCylinderDecomposition = args.optionFound("getEngineCylinderDecomposition");

    if(getEngineCylinderDecomposition)
    {


        //runTime.setTime(startTime);

        volScalarField processorIndexing
        (
            IOobject
            (
                "processorIndexing",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        labelIOList processorIndexes
        (
            IOobject
            (
                "engineCylinderDecomposition",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            labelList(processorIndexing.internalField().size(), 0)
        );

        forAll(processorIndexes, i)
        {
            processorIndexes[i] =  label(round(processorIndexing[i]));
        }

        Info << "max processorIndexes = " << max(processorIndexing).value() << ", min processorIndexes = " << min(processorIndexing).value() << endl;
        
        processorIndexes.write();
    }
    else
    {
        IOdictionary decompositionDict
        (
            IOobject
            (
                "decomposeParDict",
                 runTime.system(),
                 mesh,
                 IOobject::MUST_READ,
                 IOobject::NO_WRITE
            )
        );
        
        Switch preserveCyclics(decompositionDict.lookup("preserveCyclics"));
        
        word pistonLayerFacesName
        (
            decompositionDict.lookup("pistonLayerFacesName")
        );
        
        wordList cellZonesToDecompose
        (
            decompositionDict.lookup("cellZonesToDecompose")
        );
        
        label nSubDomains = readLabel(decompositionDict.lookup("numberOfSubdomains"));
        
        word methodOfDivision(decompositionDict.lookupOrDefault<word>("methodOfDivision", "concentric"));
        
        if(methodOfDivision == "rays")
        {
            Info << "Selected rays decomposition method" << endl;
            #include "decomposeRays.H"
        }
        else if(methodOfDivision == "concentricBalanced")
        {
            Info << "Selected concentric decomposition method" << endl;
            #include "decomposeConcentricBalanced.H"
        }
        else if(methodOfDivision == "concentricAndRays")
        {
            Info << "Selected concentric and rays decomposition method" << endl;
            #include "decomposeConcentricAndRays.H"
        }
        else
        {
            Info << "Selected concentric decomposition method" << endl;
            #include "decomposeConcentric.H"
        }
    }
    
    {
        
        Info << "setting decompositionDict" << endl;
        
        IOdictionary decompositionDict
        (
            IOobject
            (
                "decomposeParDict",
                 runTime.system(),
                 mesh,
                 IOobject::MUST_READ,
                 IOobject::NO_WRITE
            )
        );
        
        Switch correctLayeringFaces(decompositionDict.lookupOrDefault<Switch>("correctLayeringFaces", false));
        
        if (correctLayeringFaces)
        {
            word pistonLayerFacesName
            (
                decompositionDict.lookup("pistonLayerFacesName")
            );
            
            Info << "Reallocating cell adressing to have consistent owner-neighbour pairs for face zone " << pistonLayerFacesName << endl;
            
            #include "correctLayeringFaces.H"
        }
    }
    
    Info<< "Finised decomposition in = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    return 0;


}


// ************************************************************************* //
