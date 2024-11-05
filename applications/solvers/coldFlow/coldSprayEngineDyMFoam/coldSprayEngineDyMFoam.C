/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

Application
    engineFoam

Description
    Transient solver for compressible, turbulent engine flow with a spray
    particle cloud.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"


#include "fluidThermoMomentumTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "basicSprayCloud.H"
#include "psiReactionThermo.H"

#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"

#include "LibICECFD.H"
#include "engineTimes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H

    #define _withSpray

    #include "postProcess.H"

    #include "addTimeStepControlOptions.H"
    
    #include "setRootCaseLists.H"

    #include "createEngineTime.H"

    #include "setLibICEStartEndTimes.H"

    #include "createEngineDynamicMesh.H"
    #include "createControl.H"
    #include "readEngineTimeControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"

    #include "setLibICEDeltaTOptions.H"

    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"
    #include "startSummary.H"
    
    #include "readBasicCombustionProperties.H"
    
    #include "createGasProperties.H"

    #include "createZZ2.H"

    
    #define _isEngineSolver
    #define _nonReacting

    #include "check2DSprayCase.H"
    
    #include "readMeshFluxOptions.H"
    #include "readTotalEnergyOptions.H"

    #include "createBasicLibICEOutput.H"
    #include "createHeatTransferOutput.H"
    #include "setInitialFlameletDomainAverageData.H"
    #include "createBasicLibICEOutputSets.H"
    #include "createChargeMotionsLibICEOutput.H"
    #include "createLibICEFuelCheckOutput.H" 
    #include "createLibICESprayOutput.H" 
    
    bool firstTimeStep = true;
    
    #include "writeBasicLibICEOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeBasicLibICEOutputSets.H"
    #include "writeChargeMotionsLibICEOutput.H"
    #include "writeLibICESprayOutput.H" 
    
    bool fixLinerVelocity(runTime.engineDict().lookupOrDefault("fixLinerVelocity", false));

    turbulence->validate();

    #include "readTimeStepList.H"
    
    #include "readTimeStepOptions.H"
    #include "createVariableTimeStep.H"    
    
    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }    

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readEngineTimeControls.H"
        #include "compressibleCourantNo.H"
        
        if(!multipleTimeSteps)
        {
            #include "setDeltaT.H"
        }
        else
        {
            #include "setVariableTimeStep.H"
        }
        
        #include "adjustTimeStepForTimeStepList.H"

        runTime++;

        Info<< "Crank angle = " << runTime.theta() << runTime.unit() << endl;

        // Store the particle positions
        #ifdef _withSpray
        parcels.storeGlobalPositions();
        #endif
        
        bool meshChanged = mesh.update();

        if(meshChanged)
        {
            turbulence->momentumTransportModel::correct();
        }
        
        if(mesh.moving())
        {
            meshFlux = fvc::interpolate(rho) * fvc::meshPhi(rho, U);
        }

        surfaceScalarField::Boundary& bMeshFlux = meshFlux.boundaryFieldRef();
        forAll(phiFixPatchIDs, patchi)
        {
            label patchID = phiFixPatchIDs[patchi];
            forAll(bMeshFlux[patchID], facei)
            {
                bMeshFlux[patchID][facei] = 0.0;
            }
        }

        phi -= meshFlux;

        #ifdef _withSpray
        parcels.evolve();
        cumEvapMass += fvc::domainIntegrate(parcels.Srho()).value()*runTime.deltaTValue();
        #endif

        #include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
        
            #include "UEqn.H"
            #include "YEqn.H"
                        
            #include "ZEqn.H"
            #include "EEqn.H"
            
            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
                thermophysicalTransport->correct();
            }
        }

        #include "logSummary.H"

        #include "writeBasicLibICEOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeBasicLibICEOutputSets.H"
        #include "writeChargeMotionsLibICEOutput.H"
        #include "writeLibICEFuelCheckOutput.H" 
        #include "writeLibICESprayOutput.H" 
        
        rho = thermo.rho();
    
        phi += meshFlux;
            
        #include "checkTimeStepList.H"

        runTime.write();

        firstTimeStep = false;            
        
        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
