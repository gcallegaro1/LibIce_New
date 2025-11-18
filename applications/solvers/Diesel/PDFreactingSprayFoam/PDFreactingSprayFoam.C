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
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"
#include "basicSprayCloud.H"
#include "psiReactionThermo.H"
#include "CombustionModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "LibICECFD.H"

#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"
#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "PDFCombustionModel.H"

#include "sootModel.H"

#include "combustionTime.H" 

typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define _withSpray
    #define _directChemistryIntegration

    #define _splitHeatTransfer
	#define _localheatTransfer

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    //#include "createTime.H"
	#include "createCombustionTime.H" 
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"
    #include "createFields.H"
  //  #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    //Switch includeSprayOnVariance(combustionProperties.lookup(includeSprayOnVariance));

  //  #include "createGasProperties.H"

    #include "createZZ2.H"

    #include "createPDFCombustionModel.H"

    #include "createSoot.H"

    #include "check2DSprayCase.H"
    #include "createBasicLibICEOutput.H"
    #include "setInitialFlameletDomainAverageData.H"

    bool firstTimeStep = true;

    #include "createBasicSprayOutput.H"
   // #include "createLibICEFuelCheckOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    #include "createLibICESpeciesOutput.H"
    #include "createBasicPDFCombustionOutput.H"

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"
    #include "writeLibICESpeciesOutput.H"
    #include "writeBasicPDFCombustionOutput.H"

    #include "createDropletDistributionOutput.H"
    #include "createDropletCollisionOutput.H"

    #include "readCoNumOptions.H"


    turbulence->validate();
    scalar deltaP = 0;
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {

        scalar pAvOld = p.weightedAverage(mesh.V()).value();
        p0Work = pAvOld;
        v0Work = gSum(mesh.V())*nSectors;

        deltaP = -p.weightedAverage(mesh.V()).value();
        #include "readDyMControls.H"
        #include "computeht0.H"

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
        #include "updateFlameletAverageData.H"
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

        parcels.evolve();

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
                turbulence->correct();
                thermophysicalTransport->correct();
            }
        }

        dieselSoot->calculate();

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"

        #include "writeDropletDistributionOutput.H"
        #include "writeDropletCollisionOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeLibICESpeciesOutput.H"
        #include "writeBasicPDFCombustionOutput.H"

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
