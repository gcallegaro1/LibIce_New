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

#include "wallFvPatch.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"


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
typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H    
    #define _isEngineSolver
    #define _withSpray
    #define _tabulatedKinetics

    #include "postProcess.H"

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
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    #include "createGasProperties.H"

    #include "createZZ2.H"

    #include "createFlameletLibrary.H"
    #include "createNOxLibrary.H"
    
    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"
    #include "createNOxFields.H"

    #include "createScalarDissipationRate.H"
    #include "initializeProgressVariable.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createLibICEMixingOutput.H"

    turbulence->validate();
    
    label curTimeLabel = -1;

    label curTimeLabelOld = curTimeLabel;
    bool changedTimeStep = false;        
    
    #include "check2DSprayCase.H"
    #include "setInitialFlameletDomainAverageData.H"

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"
    #include "writeLibICEMixingOutput.H"

    #include "readTimeStepOptions.H"
    
    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }
    
    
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
        
        // Store momentum to set rhoUf for introduced faces.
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
        
        phi -= meshFlux;

        Info << "Evolving Spray" << endl;
        
        parcels.evolve();

        //smsField = dieselSpray.momentumSource();

        surfaceScalarField phiNoRho = phi/fvc::interpolate(rho);
        volScalarField rhoOld = rho;

        volScalarField ChiStForLib = sdr->ChiSt();

        forAll(ChiStForLib, celli)
        {
            ChiStForLib[celli] = max(ChiStForLib[celli], 10.);
        }

        volScalarField tuCut("TuCut", Tu);

        forAll(tuCut, celli)
        {
            tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
        }

        //volScalarField invTauRes = 1.0 / (tauRes + dimensionedScalar("SMALL", dimTime, SMALL));

        volScalarField TuForRR("TuForRR", Tu);

       // const volScalarField& pvForPVS = const_cast<volScalarField&>
        //(mesh.lookupObject<volScalarField>(fieldNameForPvSource));

        //const volScalarField& TuForPVS = const_cast<volScalarField&>
        //(mesh.lookupObject<volScalarField>(TempNameForPvSource));
        
      /*  if(flamelets->getNextChemistryTable(pAvOld))
        {
            Pout << "chemistry table needs to be updated" <<endl;
        }
        */
       // Pout << "pvs pre, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField()) << endl;

   /*     volScalarField pvS
        (
            computePVS?
            flamelets->pvSource
            (
                runTime.deltaTValue(),
                Z,
                segZ2,
                pvForPVS,
                segC2,
                ChiSt,
                TuForPVS,
//                Tu,
                p,
                rho,
                Y,
                h,
                ShSource
            )()
            :
            volScalarField
            (
                IOobject
                (
                    "pvNone",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero",dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );


        Pout << "pvs post, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField()) << endl;

        Info << "Max PVS = " << max(pvS).value() << endl;
        Info << "Min PVS = " << min(pvS).value() << endl;*/

   /*     volScalarField pv2S =
        rho * flamelets->pv2Source
        (
            runTime.deltaTValue(),
            Z,
            segZ2,
            normalizedC,
//            normalizedCForRR,
            segC2,
            ChiSt,
            tuCut,
            p,
            ShSource,
            pvS
        );
*/
        scalar totFuel = fvc::domainIntegrate(rho*Z).value();

        Info << "totFuel = " << totFuel << ", minFuelVap = " << minFuelVap << endl;

     //   if(totFuel < minFuelVap)
       // {
         //   pvS *= 0.0;
        //}

      //  #include "rhoEqn.H"
        PtrList<volScalarField::Internal> evapSpray(Y.size());

        forAll(evapSpray, ns)
        {
            evapSpray.set
            (
                ns,
                new volScalarField::Internal ("evapSpray"+Foam::name(ns), parcels.Srho(ns)())
            );
        }
        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            #include "rhoEqn.H"
            Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
            #include "UEqn.H"
            #include "mvConvection.H"
          //  #include "YEqn.H"
            scalar totFuel = fvc::domainIntegrate(rho*Z).value();
           // Pout << "PRE: updating Chi with Zst = " << flamelets->stoichiometricMixtureFraction()  << ", Zst Chi = " << sdr->stoichiometricMixtureFraction() << endl;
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

         //   #include "EEqn.H"

            #include "ZTracersEqn.H"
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
        dieselSoot->calculate();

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

        if (runTime.write())
        {
            //chemistry.dQ()().write();
            forAll(Y, i)
            {
                Y[i].write();
            }
        }

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writeLibICECombustionOutput.H"        
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeLibICEMixingOutput.H"
        #include "spraySummary.H"
        
        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
