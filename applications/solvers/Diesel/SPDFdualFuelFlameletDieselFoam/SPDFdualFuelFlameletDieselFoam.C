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
#include "dualFuelFlameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

//#include "mixtureFractionVarianceFunctions.H"
#include "computeChiStMean.H"

#include "LibICECFD.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "unburnedAngelbergerWallFunctionFvPatchScalarField.H"
#include "unburnedHanReitzWallFunctionFvPatchScalarField.H"
#include "unburnedHuhChangWallFunctionFvPatchScalarField.H"

#include "fixedSPDFEnthalpyFvPatchScalarField.H"
#include "fixedSPDFTotalEnthalpyFvPatchScalarField.H"
#include "fixedSPDFTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientSPDFEnthalpyFvPatchScalarField.H"
#include "gradientSPDFTotalEnthalpyFvPatchScalarField.H"
#include "gradientSPDFTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedSPDFEnthalpyFvPatchScalarField.H"
#include "mixedSPDFTotalEnthalpyFvPatchScalarField.H"
#include "mixedSPDFTotalUnburntEnthalpyFvPatchScalarField.H"

typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define _withSpray
    #define _tabulatedKinetics
    #define _dualFuelDualTable
    #define _multipleKinTables

    //#define _splitHeatTransfer
	//#define _localheatTransfer

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    #include "createGasProperties.H"

    #include "createZZ2.H"

    #include "createDualFuelFlameletLibrary.H"
    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"

    #include "createScalarDissipationRate.H"
    #include "initializeProgressVariable.H"

    #include "createSPDFFields.H"
    #include "initializeSPDFProgressVariable.H"


    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createSPDFOutput.H"
    #include "createJetJetInteractionData.H"
    
    #include "check2DSprayCase.H"
    #include "setInitialFlameletDomainAverageData.H"

    #include "setSPDFAverageData.H"


    bool firstTimeStep = true;

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"
    #include "writeJetJetInteractionData.H"
    
    #include "setOutputControls.H"

    #include "readCoNumOptions.H"
    
    turbulence->validate();

    scalar deltaP = 0;
    
    // * * * * * //

    PtrList<volScalarField> spdfPvS(nStochasticFields);

    forAll(spdfPvS, i)
    {
        spdfPvS.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "spdfPvSsf" + Foam::name(i),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimDensity/dimTime,0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {
        scalar pAvOld = p.weightedAverage(mesh.V()).value();
        p0Work = pAvOld;
        v0Work = gSum(mesh.V())*nSectors;

        deltaP = -p.weightedAverage(mesh.V()).value();

        #include "readDyMControls.H"
        //#include "computeht0.H"

        // Store divrhoU from the previous mesh so that it can be mapped
        // and used in correctPhi to ensure the corrected phi has the
        // same divergence
        autoPtr<volScalarField> divrhoU;
        if (correctPhi)
        {
            divrhoU = new volScalarField
            (
                "divrhoU",
                fvc::div(fvc::absolute(phi, rho, U))
            );
        }

        #include "compressibleCourantNo.H"

        if(variableCourantNumber)
        {
            #include "setDeltaTVarCo.H" 
        }
        else
        {
            #include "setDeltaT.H"
        }

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // Store momentum to set rhoUf for introduced faces.
        autoPtr<volVectorField> rhoU;
        if (rhoUf.valid())
        {
            rhoU = new volVectorField("rhoU", rho*U);
        }

        // Store the particle positions
        parcels.storeGlobalPositions();

        // Do any mesh changes
        mesh.update();

        if (mesh.changing())
        {
            MRF.update();

            if (correctPhi)
            {
                // Calculate absolute flux from the mapped surface velocity
                phi = mesh.Sf() & rhoUf();

                #include "correctPhi.H"

                // Make the fluxes relative to the mesh-motion
                fvc::makeRelative(phi, rho, U);
            }

            if (checkMeshCourantNo)
            {
                #include "meshCourantNo.H"
            }
        }

        #include "updateFlameletAverageData.H"
        #include "updateSPDFAverageData.H"

        Info << "Evolving Spray" << endl;
        parcels.evolve();

        cumEvapMass += fvc::domainIntegrate(parcels.Srho()).value()*runTime.deltaTValue();

        scalar totFuel = fvc::domainIntegrate(rho*Z).value();

        if(runTime.value() < ignitionTime)
        {
            computePVS = false;
        }
        else
        {
            computePVS = true;
        }
        
        forAll(spdfPvS, i)
        {

            volScalarField zeroField = 0.0 * spdfPvS[i];

            volScalarField segC2 = 0.0 * c;
            volScalarField segZ2 = 0.0 * Z;

            Info << "Calling pvSource for field " << i << " , max Z = " << max(SPDFZ[i]).value() << ", min Z = " << min(SPDFZ[i]).value()
                << ", max Tu = " << max(SPDFTu[i]).value() << ", min Tu = " << min(SPDFTu[i]).value() << endl;

            if(computePVS)
            {
                spdfPvS[i] = flamelets.pvSource
                (
                    runTime.deltaTValue(),
                    SPDFZFuel1[i],
                    SPDFZFuel2[i],
                    SPDFZ[i],
                    cZ2ForC*segZ2,
                    SPDFnormalizedC[i],
                    segC2,
                    ChiSt,
                    SPDFTu[i],
                    p,
                    rho,
                    SPDFY[i],
                    SPDFh[i],
                    ShSource
                );
            }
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

                if(flamelets.ChiNeeded())
                {
                    updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
                    sdr->computeFz();
                    sdr->computeChiSt();
                }
            }

            #include "ZEqns.H"
            #include "ZTracersEqn.H"
            
            #include "advDiffReact.H"

            #include "computeSPDFCp.H"
            
            if(nStochasticFields > 1)
            {
                #include "mixing.H"
            }
            
            #include "computeSPDFCp.H"

            if(nStochasticFields > 1)
            {
                #include "WienerProcess.H"
            }
            
            Info << "pre updateHsY" << endl;
            {
                #include "updateHsY.H"
            }
            
#           include "computeVariances.H"

#           include "computeSPDFCp.H"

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


        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        //#include "writePatchHeatTransfer.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeSPDFOutput.H"
        #include "writeJetJetInteractionData.H"
    
        #include "spraySummary.H"

        rho = thermo.rho();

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
