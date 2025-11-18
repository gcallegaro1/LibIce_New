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

#include "laminarFlameSpeed.H" //GGG
#include "ignition.H" //GGG
#include "flameKernelModel.H" //GGG

#include "combustionTime.H" 

typedef gasHThermoPhysics gasMixtureProperties;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    
    #define _withSpray
    #define _tabulatedKinetics

    #define _splitHeatTransfer
	#define _localheatTransfer

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    //#include "createTime.H" 
	#include "createCombustionTime.H" 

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

    //#include "createDualFuelFlameletLibrary.H" //GGG
    #include "createFlameletLibrary.H" //GGG
    
    #include "createSoot.H"

    //#include "createAverageFreshMixture.H" //GGG
    //#include "create1DFlameKernel.H" //GGG

    scalar Cmag = readScalar(combustionProperties.lookup("Cmag")); //GGG
    

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"

    #include "createFlameSurfaceDensityModel.H" //GGG
    #include "readMultiComponentFuelProperties.H" //GGG
    

    #include "createScalarDissipationRate.H"
    #include "initializeProgressVariable.H"

    #include "createhbTb.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"
    #include "createHeatTransferOutput.H"
    #include "createLibICECombustionOutput.H"
    
    label curTimeLabel = -1;

    label curTimeLabelOld = curTimeLabel;
    bool changedTimeStep = false;        
    
    #include "check2DSprayCase.H"
    #include "setInitialFlameletDomainAverageData.H"
    
    bool firstTimeStep = true;

    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    #include "writeLibICEFlameletCombustionOutput.H"

    #include "setOutputControls.H"

    turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    scalar deltaP = 0;
    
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

        #include "updateFlameletAverageDataDualFuel.H" //GGG

        Info << "Evolving Spray" << endl;

        parcels.evolve();

        /*scalar totFuel = fvc::domainIntegrate(rho*Z).value();

        Info << "totFuel = " << totFuel << ", minFuelVap = " << minFuelVap << endl;

        PtrList<volScalarField::Internal> evapSpray(Y.size());

        forAll(evapSpray, ns)
        {
            evapSpray.set
            (
                ns,
                new volScalarField::Internal ("evapSpray"+Foam::name(ns), parcels.Srho(ns)())
            );
        }*/

        #include "pvSource.H"

        surfaceScalarField phiNoRho = phi/fvc::interpolate(rho);
        volScalarField rhoOld = rho;

        /****NEW****/

        scalar ignitedVolume = fvc::domainIntegrate(rho*normalizedC/rhob).value();
        scalar ignitedRadius = ::pow(3.0*ignitedVolume/(4.0*constant::mathematical::pi), 1.0/3.0);

        scalar kIgnition = 0;
        scalar epsIgnition = 0;
        scalar muuIgnition = 0;
        scalar rhouIgnition = 0;
        scalar massIgnition = 0;

        const volScalarField& k = turbulence->k();
        const volScalarField& epsilon = turbulence->epsilon();

        forAll(rho, celli)
        {
            scalar rhoc = rho[celli]*normalizedC[celli]*mesh.V()[celli];
            kIgnition += rhoc*k[celli];
            epsIgnition += rhoc*epsilon[celli];
            muuIgnition += rhoc*muu[celli];
            rhouIgnition += rhoc*rhou[celli];
            massIgnition += rhoc;
        }

        reduce(kIgnition, sumOp<scalar>());
        reduce(epsIgnition, sumOp<scalar>());
        reduce(muuIgnition, sumOp<scalar>());
        reduce(rhouIgnition, sumOp<scalar>());
        reduce(massIgnition, sumOp<scalar>());

        kIgnition /= (massIgnition+SMALL);
        epsIgnition /= (massIgnition+SMALL);
        muuIgnition /= (massIgnition+SMALL);
        rhouIgnition /= (massIgnition+SMALL);

        Info << "kIgnition = " << kIgnition << endl;
        Info << "epsIgnition = " << epsIgnition << endl;
        Info << "muuIgnition = " << muuIgnition << endl;
        Info << "rhouIgnition = " << rhouIgnition << endl;

        scalar TayIgnition = 10.0*muuIgnition/(rhouIgnition+SMALL)*kIgnition/(epsIgnition+SMALL);

        Info << "ignited radius = " << ignitedRadius << ", Taylor = " << TayIgnition << endl;

        scalar totZMass = fvc::domainIntegrate(rho*Z).value();
        scalar totFuelIgnitedMass = fvc::domainIntegrate(normalizedC*Z*rho).value();

        Info << "totFuelIgnitedMass = " << totFuelIgnitedMass << ", totZMass = " << totZMass << ", ratio = " << totFuelIgnitedMass/totZMass << ", ratio for ignition = " << pctIgnitedMass << endl;

        scalar flameKernelMass = 0 ;
        scalar flameKernelVolume = 0;

        forAll(b, celli)
        {
            {
                flameKernelMass += rho[celli] * normalizedC[celli] * Z[celli] * mesh.V()[celli];
                flameKernelVolume += rho[celli] * normalizedC[celli] * Z[celli] * mesh.V()[celli] / rhob[celli];
            }
        }

        reduce(flameKernelMass, sumOp<scalar>());
        reduce(flameKernelVolume, sumOp<scalar>());

        Switch ignitedKernel = false;
        volScalarField magGradb = mag(fvc::grad(b));

        forAll(magGradb, celli)
        {
            if(normalizedC[celli] > cTrans)
            {
                ignitedKernel = true;
            }
        }

        reduce(ignitedKernel, orOp<Switch>());

        Info << "flameKernelMass = " << flameKernelMass << ", totZMass = " << totZMass << ", max C = " << max(normalizedC).value() << endl;

        scalar averageLInt = ::pow(0.09, 0.75)*::pow(turbulence->k()().weightedAverage(mesh.V()).value(), 1.5)/(turbulence->epsilon()().weightedAverage(mesh.V()).value());
        scalar flameKernelRadius = ::pow(6.0 * flameKernelVolume / constant::mathematical::pi, 1.0/3.0);

        Info << "average Lint = " << averageLInt << ", flameKernelRadius = " << flameKernelRadius << endl;

        Info << "flameKernelMass/totZMass = " << flameKernelMass/totZMass
                << ", pctIgnitedMass = " << pctIgnitedMass
                << ", max(normalizedC).value() = " << max(normalizedC).value()
                << ", flameKernelRadius = " << flameKernelRadius
                << ", averageLInt = " << averageLInt << endl;

        if
        (
            !ignited
            &&
            flameKernelMass/totZMass > pctIgnitedMass
            &&
            max(normalizedC).value() > cTrans
        )
        {
            ignited = true;
        }

        if(ignited)
        {
            #include "setIgnitionCells.H"
        }

        /************************/
        
#       include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            #include "UEqn.H"
            #include "mvConvection.H"

            scalar totFuel = fvc::domainIntegrate(rho*(ZFuel1+ZFuel2)).value(); //GGG


//             Pout << "PRE: updating Chi with Zst = " << flamelets.stoichiometricMixtureFraction()  << ", Zst Chi = " << sdr->stoichiometricMixtureFraction() << endl;

            if(totFuel > minFuelVap)
            {
                updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
                
                sdr->computeFz();
                sdr->computeChiSt();
            }

            #include "ZEqns.H"
            #include "ZTracersEqn.H"

            /*f(!useNormalizedC)
            {
                #include "cEqn.H"
                #include "updateComposition.H"
            }
            else
            {
                FatalErrorIn("normalized progress variable not supported") << abort(FatalError) << endl;
            }*/ //GGG

            //GGG

            volScalarField allFuelY = Y[fuel1Index] + Y[fuel2Index];

            volScalarField gradFgradO2 = fvc::grad(allFuelY)&fvc::grad(Y[o2Index]);

            flameIndex = 0.5 *
                        (
                            1.0
                            +
                            gradFgradO2
                            /
                            (
                                mag(gradFgradO2)
                                +
                                dimensionedScalar
                                (
                                    "smallGrad", dimless/dimLength/dimLength, SMALL
                                )
                            )
                        );

            dimensionedScalar rScc = 1.0 / Scc;


            volScalarField muC("muC", turbulence->mut());
            muC = thermo.mu()+rScc * turbulence->mut();

            if(!ignited)
            {
                Info << "Auto-ignition mode" << endl;
                #include "cEqn.H" //GGG
            }
            else
            {
                Info << "Premixed flame propagation mode" << endl;
                #include "computeXi.H"
                #include "bEqn.H"
            }

            #include "updateComposition.H"

            if(!ignited)
            {
                b = 1.0 - normalizedC;
                b.correctBoundaryConditions();
                Info << "max b = " << max(b).value() << ", min b = " << min(b).value() << endl;
            }

#           include "huEqn.H"
#           include "hEqn.H"
#           include "updaterhobTb.H"

            // --- PISO loop, Pressure corrector loop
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
                
        rho = thermo.rho();
        pAv = p.weightedAverage(mesh.V()).value();
        dpdt = fvc::ddt(p);
        
        dpdtAv = dpdt.weightedAverage(mesh.V()).value();

        runTime.write();
        
        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writePatchHeatTransfer.H"
        #include "writeLibICECombustionOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"

        #include "spraySummary.H"

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
        firstTimeStep = false;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
