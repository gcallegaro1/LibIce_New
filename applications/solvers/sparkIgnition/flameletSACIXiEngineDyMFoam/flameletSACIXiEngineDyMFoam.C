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
    flameletXiEngineDyMFoam

Description
    Spark-ignition combustion solver based on Weller's Flame Area Model (FAM).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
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
#include "premixedChemicalEquilibriumflameletLibrary.H"
#include "scalarDissipationRate.H"

//#include "mixtureFractionVarianceFunctions.H"
#include "computeChiStMean.H"

#include "wallFvPatch.H"
#include "cyclicFvPatch.H"
#include "cyclicAMIFvPatch.H"
#include "wedgeFvPatch.H"


#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "unburnedAngelbergerWallFunctionFvPatchScalarField.H"
#include "unburnedHanReitzWallFunctionFvPatchScalarField.H"
#include "unburnedHuhChangWallFunctionFvPatchScalarField.H"

#include "ODESystem.H"

#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "polyTopoChanger.H"
#include "crankConRod.H"

#include "specie.H"
#include "perfectGas.H"
#include "thermo.H"
#include "janafThermo.H"
#include "absoluteEnthalpy.H"


#include "NOxLibrary.H"

#include "laminarFlameSpeed.H"
#include "ignition.H"
#include "flameKernelModel.H"

#include "prechamberFunctions.H"
#include "nutWallFunctionFvPatchScalarField.H"
#include "LibICECFD.H"
#include "engineTimes.H"


typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H
    
    #define _isEngineSolver
    #define _tabulatedKinetics
    #define _sparkIgnitionModel
    #define _splitHeatTransfer
    #define _localheatTransfer
    #define _SACISolver
    
    #include "postProcess.H"

    #include "addTimeStepControlOptions.H"
    
    #include "userOptions.H"
    #include "setRootCaseLists.H"
    #include "userOptionsCheck.H"
    
    #include "createEngineTime.H"
    #include "setLibICEStartEndTimes.H"
    #include "createEngineDynamicMesh.H"
    #include "createDyMControls.H"
//    #include "readEngineTimeControls.H"           //NOT USEFUL <----- TO BE REMOVED! It does the same of "createDyMControls.H" and simply change maxDeltaT
    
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

    #include "readMeshFluxOptions.H"

    #include "createFlameletLibrary.H"
    
    #include "createSACIFields.H"
        
    #include "createNOxLibrary.H"
                
    Switch computeNOx(true);
    if(thermo.found("computeNOx"))
    {
        computeNOx = Switch(thermo.lookup("computeNOx"));
    }

    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #ifdef _withSpray
        #include "createZTracers.H"
    #endif
    #include "createYu.H"
    
    #include "createScalarDissipationRate.H"
    #include "createTransportedEGR.H"
    #include "createDictForRestart.H"
       
    #include "createNOxFields.H"
    #include "createhhuF.H"
    #include "createFlameSurfaceDensityModel.H"
    #include "createAverageFreshMixture.H"
    #include "create1DFlameKernel.H"
    
        
    //#include "createhbTb.H"

    #include "initializeProgressVariable.H"


    #include "createBasicLibICEOutput.H"   
    #include "createBasicLibICEOutputSets.H"
    #include "createChargeMotionsLibICEOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createLibICESIOutput.H" 
    #include "createLibICEMixingOutput.H"
    #ifdef _withSpray
        #include "createBasicSprayOutput.H"       
        #include "check2DSprayCase.H"
    #endif

    #include "createSACIOutput.H"


    #include "readIgnitionVariables.H"
    
    #include "setInitialFlameletDomainAverageData.H"
    
    bool firstTimeStep = true;
    
    #include "writeBasicLibICEOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeBasicLibICEOutputSets.H"
    #include "writeLibICESIOutput.H"
    #include "writeLibICECombustionOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"   
    #include "writeLibICEMixingOutput.H"
    #ifdef _withSpray
        #include "writeBasicSprayOutput.H"       
    #endif
    #include "writeSACIOutput.H"
    
    #include "createPreMainChambersOutput.H"
    
    #include "createJetFields.H"


    #include "readTimeStepList.H"
    #include "readTimeStepOptions.H"
    #include "createVariableTimeStep.H"    
    
    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }

    #include "setOutputControls.H"
      
    turbulence->validate();
    
    scalar deltaP = 0;  //<--- IS IT USEFUL??
    
    bool afterIgnition = false;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {
    
        #include "compressibleCourantNo.H"
        
        scalar pAvOld = p.weightedAverage(mesh.V()).value();
        p0Work = pAvOld;
        v0Work = gSum(mesh.V())*nSectors;
        
        deltaP = -p.weightedAverage(mesh.V()).value();  //<--- IS IT USEFUL??
        
        #include "readDyMControls.H"
        #include "computeht0.H"
               
        if(!multipleTimeSteps)
        {
            #include "setDeltaT.H"
        }
        else
        {
            #include "setVariableTimeStep.H"
        }
        
        #include "updateFlameletAverageData.H"

        runTime++;
        
        Info<< "Crank Angle = " << runTime.timeName() << runTime.unit() << nl << endl;

        bool meshChanged = mesh.update();

        if(meshChanged)
        {
            turbulence->momentumTransportModel::correct();
            #include "updatePreMainChambersCells.H"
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
            Info << "Evolving Spray" << endl;
            parcels.evolve();
            cumEvapMass += fvc::domainIntegrate(parcels.Srho()).value()*runTime.deltaTValue();
        #endif


        Info << "PRE pimple loop: max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField())
                    << ", max Tu = " << max(Tu.internalField()) << ", min Tu = " << min(Tu.internalField()) << endl; //<--- IS IT USEFUL??


        volScalarField pvS
        (
            "pvSource",
            flamelets->pvSource
            (
                runTime.deltaTValue(),
                Z,
                segZ2,
                normalizedCFresh,                        
                segC2,
                ChiSt,
                TuFresh,                                 
                p,
                rho,
                Y,
                h,
                ShSource
            )
        );

        
        bool firstPimpleCorrLoop = true;

        #include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {            

            #include "UEqn.H"
            #include "mvConvection.H"

            scalar totFuel = fvc::domainIntegrate(rho*Z).value();

            if
            (
                (totFuel > minFuelVap)
                &&
                updateAlphaBetaPDF
            )
            {
                //<---- ADD ChiNeeded as flameletDieselFoam?
                updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);

                sdr->computeFz();
                sdr->computeChiSt();
            }

            #include "ZEqn.H"
            #include "EGREqn.H"

            #ifdef _withSpray
                #include "ZTracersEqn.H"
            #endif
            
            if(foundPrechamber)
            {
                #include "jetEqn.H"
            }

            #include "cEqn.H" //<---- Improve bEqn.H!
            #include "cFreshEqn.H" //<---- Improve bEqn.H!

            #include "updateCompositionSACI.H"
            #include "totalCombustion.H"

            #include "huEqn.H"
            #include "huFreshEqn.H"
            #include "hEqn.H"
            #include "updaterhobTb.H"

            // --- PISO loop
            while (pimple.correct())
            {
#               include "pEqn.H"
            }
            if (pimple.turbCorr())
            {
                turbulence->correct();
                thermophysicalTransport->correct();
            }
            
            firstPimpleCorrLoop = false;
        }

        dieselSoot->calculate();

        if(computeNOx)
        {
            #include "computeNOx.H"
            //#include "computeNOxFromLibrary.H"
        }


        #ifdef _withSpray
            #include "spraySummary.H"
        #endif
        
        #include "writeBasicLibICEOutput.H"
        #include "writeBasicLibICEOutputSets.H"
        #include "writeChargeMotionsLibICEOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeLibICESIOutput.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"        
        #include "writeLibICEMixingOutput.H"
        #ifdef _withSpray
            #include "writeBasicSprayOutput.H"
        #endif
        #include "writeIgnitionVariables.H"

        #include "writeSACIOutput.H"
        
//        #include "writeHeatFluxes.H"  //<---- ALREADY INCLUDED in writeHeatTransferOutput.H
//        #include "infoDataOutput.H"   //<---- ALREADY INCLUDED in all previous "write*.H" headers
/*
        if(writeOutputFolder)
        {
            #include "writeEngineOutputFolder.H"
        }
*/
        if(foundPrechamber)
        {
            #include "writePreMainChambersOutput.H"
        }

        rho = thermo.rho();
        #include "updateFieldsAfterPLoop.H"

//        #include "calculateSprayFields.H"  //<----- TO BE PORTED??

        phi += meshFlux;

        #include "checkTimeStepList.H"

        if (runTime.write())
        {
            //chemistry.dQ()().write();
            forAll(Y, i)
            {
                Y[i].write();
            }
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        firstTimeStep = false;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
