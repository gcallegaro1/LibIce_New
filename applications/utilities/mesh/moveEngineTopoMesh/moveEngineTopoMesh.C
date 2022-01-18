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
#include "cyclicFvPatch.H"
#include "argList.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "OFstream.H"
#include "velocityLaplacianFvMotionSolver.H"
#include "zeroGradientFvPatchFields.H"
#include "crankConRod.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

int main(int argc, char *argv[])
{

#   include "addArgsOptions.H"

#   include "setRootCase.H"
#   include "createEngineTime.H"

#   include "readAdditionalOptions.H"

#   include "createEngineDynamicMesh.H"

#   include "setOptions.H"

    volScalarField processorIndexing
    (
        IOobject
        (
            "processorIndexing",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet (0, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    fileName path = args.rootPath()+"/"+args.globalCaseName();

    OFstream volFile(path+"/totVol.Cyl");	
    OFstream vCylinder(path+"/vCyl.theta");

    {

	    volFile << runTime.timeName() << "\t" << sum(mesh.V()).value() << endl;    
        
        if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
        {       
            const labelList& cylinderOutputAddressing =
                    mesh.cellZones()[mesh.cellZones().findZoneID("cylinderOutputCells")];
    
            scalar vSet = 0.0;
            forAll(cylinderOutputAddressing, i)
            {
                vSet += mesh.V()[cylinderOutputAddressing[i]];
            }
            

            if(vSet > 0)
            {
                vCylinder << runTime.theta() << "   " << vSet << endl;
            }
        
        }

    }  

#   include "readTimeStepOptions.H"
    label curTimeLabel = -1;

    label curTimeLabelOld = curTimeLabel;
    bool changedTimeStep = false;
    bool firstTimeStep = true;

    if(multipleTimeSteps)
    {
#       include "setVariableTimeStep.H"
    }


    while(runTime.run())
    {
    
        if(multipleTimeSteps)
        {
    #       include "setVariableTimeStep.H"
        }

        runTime++;
    
        Info<< "Crank angle = " << runTime.timeName() << " CA-deg" << endl;

        mesh.update();

        surfaceScalarField meshFlux = mesh.phi();
        Info << "max mesh phi = " << max(meshFlux).value() << ", min mesh phi = " << min(meshFlux).value()  << endl;
        
        forAll(meshFlux.boundaryField(), patchi)
        {
            if(isA<cyclicFvPatch>(mesh.boundary()[patchi]))
            {
                Info << "boundary: " << mesh.boundary()[patchi].name() 
                    << ", max mesh phi = " << max(meshFlux.boundaryField()[patchi]) 
                    << ", min mesh phi = " << min(meshFlux.boundaryField()[patchi])  << endl; 
            }
        }

        runTime.write();
        
        if(checkEngineMesh)
        {
            mesh.checkMesh(true);
        }

	    {

		    volFile << runTime.timeName() << "\t" << sum(mesh.V()).value() << endl;

            if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
            {       
                const labelList& cylinderOutputAddressing =
                    mesh.cellZones()[mesh.cellZones().findZoneID("cylinderOutputCells")];
    
    
                scalar vSet = 0.0;
                forAll(cylinderOutputAddressing, i)
                {   
                    vSet += mesh.V()[cylinderOutputAddressing[i]];
                }
            

                if(vSet > 0)
                {
                    vCylinder << runTime.theta() << "   " << vSet << endl;
                }
        
            }

	    }


        labelList procIndex(processorIndexing.size());

        forAll(procIndex, kk)
        {
            procIndex[kk] = label(round(processorIndexing[kk]));
        }


        

/*
        labelIOList processorIndexes
        (
            IOobject
            (
                "engineCylinderDecomposition",
                runTime.constant(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            procIndex
        );

        processorIndexes.write();
*/

        labelIOList localProcessorIndexes
        (
            IOobject
            (
                "engineCylinderDecomposition",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            procIndex
        );

        if(runTime.outputTime())
        {
            localProcessorIndexes.write();
            
            volScalarField testProcessorIndexing
            (
                IOobject
                (
                    "testProcessorIndexing",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimensionSet (0, 0, 0, 0, 0), 0.0),
                zeroGradientFvPatchScalarField::typeName
            );
            
            forAll(testProcessorIndexing, kk)
            {                   
                testProcessorIndexing[kk] = label(round(processorIndexing[kk]));
            }     
            
            testProcessorIndexing.write();    
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
