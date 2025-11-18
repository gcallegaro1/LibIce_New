/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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
    dieselFoam

Description
    Solver for diesel spray and combustion using multiple flamelets.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"
#include "basicSprayCloud.H"
#include "psiReactionThermo.H"
#include "CombustionModel.H"
#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "LibICECFD.H"

#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "polyTopoChanger.H"
#include "crankConRod.H"

#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"
#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "PDFCombustionModel.H"
#include "specie.H"
#include "perfectGas.H"
#include "thermo.H"
#include "janafThermo.H"
#include "absoluteEnthalpy.H"
#include "regIOobject.H"


typedef gasHThermoPhysics gasMixtureProperties;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H    
    #define _isEngineSolver
    #define _withSpray
    #define _directChemistryIntegration

    #define _splitHeatTransfer
	#define _localheatTransfer

    #include "setRootCaseLists.H"
    #include "createEngineTime.H"

    #include "setLibICEStartEndTimes.H"

    #include "createEngineDynamicMesh.H"
    #include "createControl.H"
    #include "readEngineTimeControls.H"

    #include "createFields.H"

    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"
    
    #include "createZZ2.H"

    #include "createPDFCombustionModel.H"

    #include "readMeshFluxOptions.H"

    #include "check2DSprayCase.H"
    #include "createBasicLibICEOutput.H"
    #include "setInitialFlameletDomainAverageData.H"

    bool firstTimeStep = true;
    
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createLibICEMixingOutput.H"
    #include "createLibICESpeciesOutput.H"
    #include "createBasicPDFCombustionOutput.H"


    Info << "writeBasicLibICEOutput" << endl;    
    #include "writeBasicLibICEOutput.H"
    Info << "writeBasicSprayOutput" << endl;    
    #include "writeBasicSprayOutput.H"
    Info << "writeHeatTransferOutput" << endl;    
    #include "writeHeatTransferOutput.H"
    Info << "writeLibICEFlameletCombustionOutput" << endl;    
    #include "writeLibICEFlameletCombustionOutput.H"
    Info << "writeLibICEMixingOutput" << endl;    
    #include "writeLibICEMixingOutput.H"
    Info << "writeLibICESpeciesOutput" << endl;    
    #include "writeLibICESpeciesOutput.H"
    #include "writeBasicPDFCombustionOutput.H"
    
    turbulence->validate();

    #include "readTimeStepOptions.H"
    #include "createVariableTimeStep.H"

    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }

    scalar deltaP = 0;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {

        #include "readEngineTimeControls.H"
        #include "compressibleCourantNo.H"

        scalar pAvOld = p.weightedAverage(mesh.V()).value();
        p0Work = pAvOld;
        v0Work = gSum(mesh.V())*nSectors;

        deltaP = -p.weightedAverage(mesh.V()).value();

        #include "computeht0.H"

        if(!multipleTimeSteps)
        {
            #include "setDeltaT.H"
        }
        else
        {
            #include "setVariableTimeStep.H"
        }

        runTime++;

        Info<< "Crank angle = " << runTime.theta() << runTime.unit() << endl;

        #include "updateFlameletAverageData.H"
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
            //#include "YEqn.H"                        
            #include "mvConvection.H"
            #include "ZEqn.H"
            volScalarField& he = thermo.he();
            scM->correct(mvConvection, phi, parcels, DpDt, thermo, rho, he);
            thermo.correct();
            #include "EEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {   
                Info << "Correct turbulence" << endl;
                turbulence->correct();
                Info << "Correct TTransport" << endl;
                thermophysicalTransport->correct();
                Info << "Corrected TTransport" << endl;
            }

        }
        
        Info << "writeBasicLibICEOutput" << endl;
        #include "writeBasicLibICEOutput.H"

        Info << "writeBasicSprayOutput" << endl;
        #include "writeBasicSprayOutput.H"

        Info << "writeHeatTransferOutput" << endl;
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"

        Info << "writeLibICECombustionOutput" << endl;
        #include "writeLibICECombustionOutput.H"

        Info << "writeLibICEFlameletCombustionOutput" << endl;
        #include "writeLibICEFlameletCombustionOutput.H"

        Info << "writeLibICEMixingOutput" << endl;
        #include "writeLibICEMixingOutput.H"

        Info << "writeLibICESpeciesOutput" << endl;
        #include "writeLibICESpeciesOutput.H"
        #include "writeBasicPDFCombustionOutput.H"

        rho = thermo.rho();

        meshFlux = fvc::interpolate(rho) * fvc::meshPhi(rho, U);

        phi += meshFlux;
        
        pAv = p.weightedAverage(mesh.V()).value();
        dpdt = fvc::ddt(p);
        dpdtAv = dpdt.weightedAverage(mesh.V()).value();        

        runTime.write();


        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        firstTimeStep = false;

    }

    Info<< "End\n" << endl;

    return 0;

}


// ************************************************************************* //


