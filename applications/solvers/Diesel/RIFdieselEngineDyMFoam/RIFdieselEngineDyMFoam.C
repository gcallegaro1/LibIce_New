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

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

#include "BasicChemistryModel.H"
#include "chemistrySolver.H"

#include "flameletCombustionModel.H"

#include "computeChiStMean.H"

#include "LibICECFD.H"
#include "engineTimes.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"
#include "flameletInteractionModel.H"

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

    bool debugRIF = false;

    #define _withSpray
    #define _flameletCombustionModel
    #define _isEngineSolver

    //#include "postProcess.H"
    #include "postProcessEngine.H"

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

    #include "readFlameletCombustionProperties.H"

    #include "createZZ2Chi.H"
    #include "readMeshFluxOptions.H"    
    
    #include "createZTracers.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"

    #include "createHeatTransferOutput.H"


    #include "setInitialFlameletDomainAverageData.H"
    
    bool firstTimeStep = true;

    #include "createFlamelets.H"
    #include "createSootModel.H"

    #include "setFlameletMass.H"

    #include "readVirtualFuelProperties.H"

    #include "readMultiComponentFuelProperties.H"

    #include "createNOxFields.H"
    #include "createRRSpecies.H"

    #include "createLibICECombustionOutput.H"

    #include "createRIFOutput.H"
    #include "createLibICEMixingOutput.H"


    //#include "createDropletDistributionOutput.H"

    turbulence->validate();

    //Info << "write 1" << endl;
    #include "writeBasicLibICEOutput.H"
    //Info << "write 2" << endl;
    #include "writeBasicSprayOutput.H"
    //Info << "write 3" << endl;
    #include "writeHeatTransferOutput.H"
    //Info << "write 4" << endl;
    #include "writeLibICEFlameletCombustionOutput.H"
    //Info << "write 5" << endl;
    #include "writeLibICEMixingOutput.H"
    //Info << "write 6" << endl;

    #include "writeRIFOutput.H"
    //Info << "write 7" << endl;

    #include "readTimeStepOptions.H"
    #include "createVariableTimeStep.H"    
    
    if(multipleTimeSteps)
    {
        #include "setVariableTimeStep.H"
    }
    
    #include "setOutputControls.H"
    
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

                /*
                forAll(Y, ns)
                {
                    Info << "PRE: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }
                */
                
                #include "YEqnVirtualFuel.H"
                
                /*
                forAll(Y, ns)
                {
                    Info << "POST: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }
                */

            }
            
            #include "hEqn.H"

            // --- PISO loop
            while (pimple.correct())
            {
                #include "pEqn.H"
                //#include "pEqn.old.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
                thermophysicalTransport->correct();
            }

        }

        #include "calculateSoot.H"
        #include "computePollutants.H"
        #include "computeNOx.H"

        rho = thermo.rho();

        deltaP += p.weightedAverage(mesh.V()).value();
        deltaP /= runTime.deltaTValue();

        forAll(dpdtTot, celli)
        {
            dpdtTot[celli] = deltaP;
        }

        #include "spraySummary.H"
        #include "setFlamelets.H"

        meshFlux = fvc::interpolate(rho) * fvc::meshPhi(rho, U);

        phi += meshFlux;
        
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


