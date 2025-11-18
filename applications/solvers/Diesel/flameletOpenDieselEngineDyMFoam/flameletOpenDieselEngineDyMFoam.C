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
    sprayFoam

Description
    Transient solver for compressible, turbulent flow with a spray particle
    cloud, with optional mesh motion and mesh topology changes.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "momentumTransportModel.H"
#include "multivariateScheme.H"
#include "IFstream.H"
#include "OFstream.H"
#include "Switch.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "RASThermophysicalTransportModel.H"
#include "eddyDiffusivity.H"

#include "basicSprayCloud.H"
#include "psiReactionThermo.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "sootModel.H"
#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "progressVariable.H"

#include "getVirtualSpeciesComposition.H"

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"
#include "NOxLibrary.H"

#include "scalarDissipationRate.H"

//#include "mixtureFractionVarianceFunctions.H"
#include "computeChiStMean.H"

#include "LibICECFD.H"
#include "engineTimes.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "unburnedAngelbergerWallFunctionFvPatchScalarField.H"
#include "unburnedHanReitzWallFunctionFvPatchScalarField.H"
#include "unburnedHuhChangWallFunctionFvPatchScalarField.H"

#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "polyTopoChanger.H"
#include "crankConRod.H"

#include "specie.H"
#include "perfectGas.H"
#include "thermo.H"
#include "janafThermo.H"
#include "absoluteEnthalpy.H"
#include "regIOobject.H"


#include "cylinderAveragedFunctions.H"

typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H
    #define _isEngineSolver
    #define _withSpray
    #define _tabulatedKinetics
    #define _tracers
    //#define _debugMemory

	#define _splitHeatTransfer
	#define _localheatTransfer

    #include "addArgsOptions.H"

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createEngineTime.H"

    #include "readAdditionalOptions.H"

    #include "setLibICEStartEndTimes.H"

    #include "createEngineDynamicMesh.H"

    #include "setOptions.H"

    #include "createControl.H"
    #include "readEngineTimeControls.H"

    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    #include "createGasProperties.H"

    #include "createZZ2.H"
    #include "readMeshFluxOptions.H"    
            
    #include "createFlameletLibrary.H"

    //#include "createTempTableFields.H"

    #include "createNOxLibrary.H"

    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"
    #include "createNOxFields.H"

    #include "createScalarDissipationRate.H"
    #include "initializeProgressVariable.H"
   // #include "initializeRR.H"


    #include "createBasicLibICEOutput.H"
    #include "createBasicLibICEOutputSets.H"
    #include "createChargeMotionsLibICEOutput.H"
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createLibICEMixingOutput.H"
    #include "createLibICESprayOutput.H" 
    #include "createJetJetInteractionData.H"

    turbulence->validate();

    #include "check2DSprayCase.H"
    #include "setInitialFlameletDomainAverageData.H"

    bool firstTimeStep = true;

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicLibICEOutputSets.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"
    #include "writeLibICEMixingOutput.H"
    #include "writeChargeMotionsLibICEOutput.H"
    #include "writeLibICESprayOutput.H" 
    #include "writeJetJetInteractionData.H"
    
    #include "readTimeStepOptions.H"
    #include "createVariableTimeStep.H"

    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }

    #include "readTimeStepList.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    scalar deltaP = 0;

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

        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "updateFlameletAverageData.H"

        Info<< "Crank angle = " << runTime.theta() << runTime.unit() << endl;

        //#ifndef _debugMemory

        autoPtr<volVectorField> rhoU;
        if (rhoUf.valid())
        {
            rhoU = new volVectorField("rhoU", rho*U);
        }

        // Store the particle positions
        parcels.storeGlobalPositions();

        // Do any mesh changes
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

        Info << "Evolving Spray" << endl;

        //#ifndef _debugMemory
        parcels.evolve();
        //#endif

        surfaceScalarField phiNoRho = phi/fvc::interpolate(rho);
        volScalarField rhoOld = rho;

        volScalarField ChiStForLib = sdr->ChiSt();

        forAll(ChiStForLib, celli)
        {
            ChiStForLib[celli] = max(ChiStForLib[celli], 10.);
        }


        scalar totFuel = fvc::domainIntegrate(rho*Z).value();

        Info << "totFuel = " << totFuel << ", minFuelVap = " << minFuelVap << endl;

        PtrList<volScalarField::Internal> evapSpray(Y.size());

        forAll(evapSpray, ns)
        {
            evapSpray.set
            (
                ns,
                new volScalarField::Internal ("evapSpray"+Foam::name(ns), parcels.Srho(ns)())
            );
        }

        #include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {

            #include "UEqn.H"
            #include "mvConvection.H"

            scalar totFuel = fvc::domainIntegrate(rho*Z).value();
            //Pout << "PRE: updating Chi with Zst = " << flamelets->stoichiometricMixtureFraction()  << ", Zst Chi = " << sdr->stoichiometricMixtureFraction() << endl;
            if(totFuel > minFuelVap)
            {

                if(flamelets->ChiNeeded())
                {
                    updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
                    sdr->computeFz();
                    sdr->computeChiSt();
                }
            }

            #include "ZEqn.H"

            #include "ZTracersEqn.H"

            //#ifndef _debugMemory
            #include "pvSource.H"
        
            if(!useNormalizedC)
            {
                #include "cEqn.H"
                #include "updateComposition.H"
            }
            else
            {
                #include "cEqnNormalized.H"
                #include "updateCompositionNormalized.H"
            }

            
            #include "huEqn.H"
            #include "hEqn.H"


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


        Info << "computeNOx" << endl;

        #include "computeNOx.H"

        Info << "compute NOx post" << endl;
        #include "computeNOxFromLibrary.H"

        meshFlux = fvc::interpolate(rho) * fvc::meshPhi(rho, U);

        phi += meshFlux;

        rho = thermo.rho();
        pAv = p.weightedAverage(mesh.V()).value();
        dpdt = fvc::ddt(p);

        dpdtAv = (pAv - pAvOld)/runTime.deltaTValue();

        if (timeStepList)
        {
            forAll (timeStepValues, i)
            {
                if
                (
                    mag(timeStepValues[i] - runTime.theta())
                  < 0.5*runTime.deltaTheta()                                 \
                )
                {
                    Info<< "Saving timestep " << timeStepValues[i]
                        << " CA-deg." << endl;
                    Info<< "For time step value << timeStepValues[i]"
                        << " we should have saved" << endl;
                    runTime.writeNow();
                    forAll(Y, i)
                    {
                        Y[i].write();
                    }
                    break;
                }
            }
        }

        if
        (
            mag(runTime.value() - runTime.endTime().value())
            < 0.5*runTime.deltaTValue()
        )
        {
            runTime.writeNow();
            forAll(Y, i)
            {
                Y[i].write();
            }
        }


        if (runTime.write())
        {
            //chemistry.dQ()().write();
            forAll(Y, i)
            {
                Y[i].write();
            }
        }

        //Info << "objects are : " << mesh.names() << endl;

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicLibICEOutputSets.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeLibICEMixingOutput.H"
        #include "writeChargeMotionsLibICEOutput.H"
        #include "writeLibICESprayOutput.H" 
        #include "writeJetJetInteractionData.H"
    
        #include "spraySummary.H"

        //#endif

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        firstTimeStep = false;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
