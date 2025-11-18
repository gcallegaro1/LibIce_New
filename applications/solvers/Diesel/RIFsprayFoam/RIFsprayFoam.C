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

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

#include "BasicChemistryModel.H"
#include "chemistrySolver.H"

#include "flameletCombustionModel.H"

#include "computeChiStMean.H"

#include "LibICECFD.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"
#include "flameletInteractionModel.H"

#include "combustionTime.H"

typedef gasHThermoPhysics gasMixtureProperties;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    bool debugRIF = false;

    #define _withSpray
    #define _flameletCombustionModel
    #define _multiComponentSupport
    #define _haNative
    #define _splitHeatTransfer
	#define _localheatTransfer

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createCombustionTime.H"
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"

    #include "createFields.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"
    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    #include "readFlameletCombustionProperties.H"

    #include "createZZ2Chi.H"

    #include "createZTracers.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"

    #include "createHeatTransferOutput.H"


    #include "setInitialFlameletDomainAverageData.H"

    bool firstTimeStep = true;

    #include "createFlamelets.H"
    #include "createSootModel.H"

    Info << "createSootModel" << endl;
    #include "setFlameletMass.H"
    Info << "setFlameletMass" << endl;
    #include "readVirtualFuelProperties.H"
    Info << "readVirtualFuelProperties" << endl;

    #include "readMultiComponentFuelProperties.H"
    Info << "readMultiComponentFuelProperties" << endl;

    #include "createRRSpecies.H"
    Info << "createRRSpecies" << endl;
    #include "createLibICECombustionOutput.H"
    Info << "createLibICECombustionOutput" << endl;
    #include "createLibICEMixingOutput.H"
    Info << "createLibICEMixingOutput" << endl;


    #include "createRIFOutput.H"


    //#include "createDropletDistributionOutput.H"

    Info << "pre turbulence validate" << endl;
    turbulence->validate();
    Info << "post turbulence validate" << endl;


    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"
    #include "writeLibICEMixingOutput.H"
    #include "writeRIFOutput.H"

    #include "setOutputControls.H"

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
        #include "setDeltaT.H"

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
        cumEvapMass += fvc::domainIntegrate(parcels.Srho()).value()*runTime.deltaTValue();

        #include  "solveFlamelets.H"

        //#include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {

            #include "rhoEqn.H"
            #include "UEqn.H"

            tmp<fv::convectionScheme<scalar> > mvConvection
            (
                fv::convectionScheme<scalar>::New
                (
                    mesh,
                    fields,
                    phi,
                    mesh.divScheme("div(phi,Yi_h)")
                )
            );

            #include "ZEqns.H"
            #include "ZTracersEqn.H"

            if(!virtualFuel)
            {
                #include "YEqn.H"
            }
            else
            {


                forAll(Y, ns)
                {
                    //Info << "PRE: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }

                #include "YEqnVirtualFuel.H"

                forAll(Y, ns)
                {
                    //Info << "POST: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }


            }
            #include "EaEqn.H"

            // --- PISO loop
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

        #include "calculateSoot.H"
        #include "computePollutants.H"

        #include "spraySummary.H"


        rho = thermo.rho();

        deltaP += p.weightedAverage(mesh.V()).value();
        deltaP /= runTime.deltaTValue();

        forAll(dpdtTot, celli)
        {
            dpdtTot[celli] = deltaP;
        }

        #include "setFlamelets.H"

        if (runTime.write())
        {
//            chemistry.dQ()().write();
            forAll(Y, ns)
            {
                Y[ns].write();
            }

            IOdictionary flameletProperties
            (
                IOobject
                (
                    "flameletData",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE,
                    false
                )
            );

            flameletProperties.add("curFlameletIndex", curFlameletIndex);
            flameletProperties.regIOobject::write();

        }


        Info << "Max Z = " << max(Z).value() << endl;
        Info << "Min Z = " << min(Z).value() << endl;
        Info << "Max Z2 = " << max(Z2).value() << endl;

        pAv = p.weightedAverage(mesh.V()).value();
        dpdt = fvc::ddt(p);
        dpdtAv = (pAv - pAvOld)/runTime.deltaTValue();

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeLibICEMixingOutput.H"
        #include "writeRIFOutput.H"

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        firstTimeStep = false;

    }

    Info<< "End\n" << endl;

    return 0;

}


// ************************************************************************* //


