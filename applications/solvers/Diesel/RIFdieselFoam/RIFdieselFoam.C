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

#include "wallFvPatch.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"
#include "flameletInteractionModel.H"

typedef gasHThermoPhysics gasMixtureProperties;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    bool debugRIF = false;

    #define _withSpray

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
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


    scalar gasMass0 = fvc::domainIntegrate(rho).value();

    if (twoDSpray)
    {
        gasMass0 *= constant::mathematical::twoPi/angleOfWedge;
    }

    scalar totMassInjected = 0;

    forAll(parcels.injectors(), inji)
    {
        totMassInjected += parcels.injectors()[inji].massInjected();
    }

    gasMass0 -=
        totMassInjected - parcels.massInSystem();


    #include "createZTracers.H"

    #include "createBasicLibICEOutput.H"
    #include "createBasicSprayOutput.H"

    #include "createHeatTransferOutput.H"

    #include "createLibICECombustionOutput.H"

    scalar totMass0 = fvc::domainIntegrate(rho).value();

    scalarField mass0(Y.size(), 0.0);

    forAll(mass0, ns)
    {
        mass0[ns] = (fvc::domainIntegrate(rho*Y[ns])).value();
    }

    scalar massRho0 = fvc::domainIntegrate(rho).value();
    scalar massRhoZ0 = fvc::domainIntegrate(rho*Z).value();

    scalar pAvOld = p.weightedAverage(mesh.V()).value();

    scalar eTot0 = 0.0;

    forAll(rho, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(Y, kk)
        {
            mixture += Y[kk][celli] * gasProperties[kk];
        }
        eTot0 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
    }
    reduce(eTot0, sumOp<scalar>());


    bool firstTimeStep = true;

    PtrList<scalarField> mass0InFlamelets(nFlamelets);
    forAll(mass0InFlamelets, mi)
    {
        mass0InFlamelets.set
        (
            mi,
            new scalarField(Y.size(), 0.0)
        );
    }

    if(!firstTimeStep)
    {
        forAll(mass0InFlamelets, mi)
        {
            forAll(mass0InFlamelets[mi], ns)
            {
                mass0InFlamelets[mi][ns] = (fvc::domainIntegrate(rho*Y[ns]*If[mi])).value();
            }
        }
    }

    #include "createFlamelets.H"
    #include "createSootModel.H"

    #include "setFlameletMass.H"

    #include "readVirtualFuelProperties.H"

    #include "readMultiComponentFuelProperties.H"

    #include "createRRSpecies.H"

    #include "createRIFOutput.H"

    //#include "createDropletDistributionOutput.H"

    Info << "pre turbulence validate" << endl;
    turbulence->validate();
    Info << "post turbulence validate" << endl;


    #include "writeBasicLibICEOutput.H"
    #include "writeBasicSprayOutput.H"
    #include "writeHeatTransferOutput.H"
    Info << "writeLibICEFlameletCombustionOutput" << endl;
    #include "writeLibICEFlameletCombustionOutput.H"
    Info << "writeRIFOutput" << endl;
    #include "writeRIFOutput.H"
    Info << "writeRIFOutput END" << endl;


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {

        scalar pAvOld = p.weightedAverage(mesh.V()).value();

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

        scalarField mass0(Y.size(), 0.0);

        forAll(mass0, ns)
        {
            mass0[ns] = (fvc::domainIntegrate(rho*Y[ns])).value();
        }

        PtrList<scalarField> mass0InFlamelets(nFlamelets);
        forAll(mass0InFlamelets, mi)
        {
            mass0InFlamelets.set
            (
                mi,
                new scalarField(Y.size(), 0.0)
            );
        }

        if(!firstTimeStep)
        {
            forAll(mass0InFlamelets, mi)
            {
                forAll(mass0InFlamelets[mi], ns)
                {
                    mass0InFlamelets[mi][ns] = (fvc::domainIntegrate(rho*Y[ns]*If[mi])).value();
                }
            }
        }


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

        #include  "solveFlamelets.H"

        #include "rhoEqn.H"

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
                    Info << "PRE: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }

                #include "YEqnVirtualFuel.H"

                forAll(Y, ns)
                {
                    Info << "POST: Y name = " << Y[ns].name() << ", max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
                }


            }
            #include "hEqn.H"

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

        #include "writeBasicLibICEOutput.H"
        #include "writeBasicSprayOutput.H"
        #include "writeHeatTransferOutput.H"
        #include "writeLibICEFlameletCombustionOutput.H"
        #include "writeRIFOutput.H"
        #include "spraySummary.H"


        rho = thermo.rho();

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
        dpdtAv = dpdt.weightedAverage(mesh.V()).value();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        firstTimeStep = false;

    }

    Info<< "End\n" << endl;

    return 0;

}


// ************************************************************************* //


