/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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
    dieselFoam

Description
    Solver for diesel spray and combustion.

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
// #include "flameletCombustionLibrary.H"
#include "tripleFuelFlameletCombustionLibrary.H"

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


typedef gasHThermoPhysics gasMixtureProperties;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    #define _withSpray
    #define _tabulatedKinetics
	#define _multipleKinTables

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

//     #include "createFlameletLibrary.H"
    #include "createTripleFuelFlameletLibrary.H"
    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"

    #include "createScalarDissipationRate.H"
    #include "initializeProgressVariable.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"

    #include "check2DSprayCase.H"
    #include "setInitialFlameletDomainAverageData.H"
    
    bool firstTimeStep = true;

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"

    turbulence->validate();

    scalar deltaP = 0;
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    Info << "max p = " << max(p).value() << ", min p = " << min(p).value() << endl;

    while (runTime.run())
    {
     
        scalar pAvOld = p.weightedAverage(mesh.V()).value();
        p0Work = pAvOld;
        v0Work = gSum(mesh.V())*nSectors;

        deltaP = -p.weightedAverage(mesh.V()).value();

        #include "readDyMControls.H"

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
        #include "setDeltaT.H"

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

        Info << "Evolving Spray" << endl;

        parcels.evolve();

        cumEvapMass += fvc::domainIntegrate(parcels.Srho()).value()*runTime.deltaTValue();
        
#       include "rhoEqn.H"

//         Info << "max Sevap = " << max(Sevap.internalField()) << endl;
//         Info << "min Sevap = " << min(Sevap.internalField()) << endl;

        while (pimple.loop())
        {

//             #include "rhoEqn.H"

            #include "UEqn.H"

            #include "mvConvection.H"

            scalar totFuel = fvc::domainIntegrate(rho*Z).value();


//             Pout << "PRE: updating Chi with Zst = " << flamelets.stoichiometricMixtureFraction()  << ", Zst Chi = " << sdr->stoichiometricMixtureFraction() << endl;

//             if(totFuel > minFuelVap)
//             {
// 
//                 if(flamelets->ChiNeeded())
//                 {
//                     updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
//                     sdr->computeFz();
//                     sdr->computeChiSt();
//                 }
//             }

            #include "ZEqns.H"
            #include "ZTracersEqn.H"

            #include "pvSource.H"

            if(!useNormalizedC)
            {
                #include "cEqn.H"
                #include "updateComposition.H"
            }
            else
            {
                FatalErrorIn("normalized progress variable not supported") << abort(FatalError) << endl;
            }

#           include "huEqn.H"
#           include "hEqn.H"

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

        }

        dieselSoot->calculate();
        
        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"

// #       include "limitEpsilon.H"

#       include "spraySummary.H"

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
