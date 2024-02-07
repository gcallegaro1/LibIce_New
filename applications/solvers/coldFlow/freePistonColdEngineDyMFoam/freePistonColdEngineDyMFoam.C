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

#include "psiReactionThermo.H"

#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "crankConRod.H"

#include "freePistonLinearGenerator.H"

#include "gasExchangeSystem.H"
#include "heatRelease.H"

#include "LibICECFD.H"
#include "engineTimes.H"
#include "PIDController.H"


//#include "freePiston.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createFreePistonEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H

    #include "postProcess.H"

    #include "addTimeStepControlOptions.H"
    
    #include "setRootCaseLists.H"
    #include "createFreePistonEngineTime.H"

    #include "setLibICEStartEndTimes.H"
    
    #include "createEngineDynamicMesh.H"
    #include "createControl.H"
    #include "readEngineTimeControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "createTracers.H"

    #include "setLibICEDeltaTOptions.H"
    
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"
    #include "startSummary.H"
    
    #include "readBasicCombustionProperties.H"
    
    #include "createGasProperties.H"

    #include "createZZ2.H"

    #include "readCombustionProperties.H"

    #include "createCombustionAndGasExhange.H"
    

    #define _isEngineSolver

    #include "createBasicLibICEOutput.H"

    #include "createBasicLibICEOutputSets.H"

    #include "createChargeMotionsLibICEOutput.H"

    #include "createFreePistonGeneratorOutput.H"
    
    #include "writeFreePistonGeneratorOutput.H"
    
    #include "writeBasicLibICEOutput.H"

    #include "writeBasicLibICEOutputSets.H"

    #include "writeChargeMotionsLibICEOutput.H"

    bool fixLinerVelocity(runTime.engineDict().lookupOrDefault("fixLinerVelocity", false));

    turbulence->validate();

    #include "readTimeStepList.H"

    #include "createMultiCycleControl.H"

    runTime.setGasSpringVolume();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readEngineTimeControls.H"
        #include "compressibleCourantNo.H"
        #include "setDeltaT.H"

        runTime++;

        scalar p0Work = p.weightedAverage(mesh.V()).value();
        scalar V0Work = gSum(mesh.V());


        Info<< "Crank angle = " << runTime.theta() << runTime.unit() << endl;
        
        bool meshChanged = mesh.update();

        if(meshChanged)
        {
            turbulence->momentumTransportModel::correct();
        }

        if(mesh.moving())
        {
            meshFlux = fvc::interpolate(rho) * fvc::meshPhi(rho, U);
        }

        phi -= meshFlux;

        gasExchange->update();

        Info << "checking ignition , H = " << runTime.pistonHeadDistance() << ", ignitionH = " << ignitionH << endl;
        if(runTime.pistonHeadDistance() < ignitionH && !ignitionSet)
        {            
            Info << "Setting ignition, H = " << runTime.pistonHeadDistance() << endl;
            heatReleaseComb->setIgnitionTime(runTime.value()); 
            ignitionSet = true;      
            //runTime.setElectricLoad();
            trapAirMass = fvc::domainIntegrate(rho*composition.Y("air")).value();
            trapFuelMass = fvc::domainIntegrate(rho*composition.Y("fuel")).value();
        }        
        
        heatReleaseComb->update(gasProperties);

        #include "rhoEqn.H"


        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
        
            #include "UEqn.H"
            #include "YEqn.H"
            #include "YtEqn.H"

            #include "EEqn.H"
            //#include "EaEqn.H"

            #include "ZEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
            }
        }

        //#include "logSummary.H"

        scalar p1Work = p.weightedAverage(mesh.V()).value();
        scalar V1Work = gSum(mesh.V());
        
        #include "writeBasicLibICEOutput.H"
        #include "writeBasicLibICEOutputSets.H"
        #include "writeChargeMotionsLibICEOutput.H"
        #include "writeFreePistonGeneratorOutput.H"
        
        rho = thermo.rho();
    
        #include "checkTimeStepList.H"

        phi += meshFlux;

        #include "checkCycle.H"
        
        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
