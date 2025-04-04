/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2020 OpenFOAM Foundation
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
    coldFoam

Description
    Transient solver for non-reacting, compressible, turbulent flow
    with species transport.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "combustionTime.H"
#include "dynamicFvMesh.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "psiReactionThermo.H"

#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H" //<--- CHECK if correct! (new addition)

#include "LibICECFD.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createCombustionTime.H
    #define CREATE_MESH createDynamicFvMesh.H
    #define _isCombustionSolver
    #define _nonReacting
    #define _localheatTransfer  //<--- CHECK if correct! (new addition) - heat fluxes calc
    #define _splitHeatTransfer  //<--- CHECK if correct! (new addition) - heat fluxes calc
    
    #include "postProcess.H"

    #include "addTimeStepControlOptions.H"  //<--- CHECK if correct! (new addition)

    #include "setRootCaseLists.H"
    #include "createCombustionTime.H"

    #include "setLibICEStartEndTimes.H"
    
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"

    #include "setLibICEDeltaTOptions.H"
    
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"
    
    #include "createGasProperties.H"

    #include "createZZ2.H"
    //scalar stoichiometricMixtureFraction(readScalar(combustionProperties.lookup("stoichiometricMixtureFraction"))); //<--- CHECK if correct! - REMOVED!
    #include "readMeshFluxOptions.H"
    #include "readTotalEnergyOptions.H"
    
    #include "createBasicLibICEOutput.H"  
    #include "createBasicLibICEOutputSets.H"
    #include "createLibICEMixingOutput.H"
    #include "createHeatTransferOutput.H"   //<--- CHECK if correct! (new addition) - heat fluxes calc
    
    //#include "setInitialFlameletDomainAverageData.H"     //<--- CHECK if useful! (new addition)
    
    bool firstTimeStep = true;

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicLibICEOutputSets.H"
    #include "writeLibICEMixingOutput.H"
    #include "writeHeatTransferOutput.H"    //<--- CHECK if correct! (new addition) - heat fluxes calc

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

    while (pimple.run(runTime))
    {
        #include "readDyMControls.H"

        #include "computeht0.H" //<--- CHECK if correct! (new addition) - heat fluxes calc
        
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

        //#include "updateFlameletAverageData.H"         //<--- CHECK if useful! (new addition)

        runTime++;

        Info<< "Time = " << runTime.timeName() << runTime.unit() << nl << endl;
        
        bool meshChanged = mesh.update();

        if(meshChanged)
        {
            turbulence->momentumTransportModel::correct();
        }

        if(mesh.moving())
        {
            //phi = fvc::interpolate(rho*U) & mesh.Sf();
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

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicLibICEOutputSets.H"
        #include "writeLibICEMixingOutput.H"       
        #include "writeHeatTransferOutput.H" //<--- CHECK if correct! (new addition) - heat fluxes calc
        #include "writePatchHeatTransfer.H"  //<--- CHECK if correct! (new addition) - heat fluxes calc

        rho = thermo.rho();
        
        #include "checkTimeStepList.H"
        
        phi += meshFlux;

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
