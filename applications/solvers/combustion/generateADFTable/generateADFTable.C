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

#include "BasicChemistryModel.H"
#include "chemistrySolver.H"

#include "sootModel.H"

#include "regionModel.H"
#include "scalarDissipationRate.H"
#include "flameletCombustionModel.H"
#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"
#include "flameletInteractionModel.H"

//#include "mixtureFractionVarianceFunctions.H"
#include "computeChiStMean.H"

#include "interpolateXY.H"
//#include "interpolationTable.H"

#include "progressVariable.H"
#include "scalarIOList.H"
#include "getVirtualSpeciesComposition.H"
#include "flameletCombustionLibrary.H"
// #include "NOxLibrary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    bool debugRIF = false;

    #include "postProcess.H"

    #include "setRootCaseLists.H"

    #include "createTime.H"
    scalar finalEndTime = runTime.endTime().value();
    #include "createTimeControls.H"
    #include "createMesh.H"

//     Foam::fvMesh backupMesh
//     (
//         Foam::IOobject
//         (
//             Foam::fvMesh::defaultRegion,
//             runTime.timeName(),
//             runTime,
//             Foam::IOobject::MUST_READ
//         )
//     );
    
    forAll(mesh.C(), celli)
    {
        Info << "mesh.C()["<<celli<<"].x() " << mesh.C()[celli].x() << endl;
    }

    IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    autoPtr<flameletCombustionLibrary> fLibrary
    (
        flameletCombustionLibrary::New
        (
            tableGenDict,
            runTime
        )
    );
    Info << "Table will include " << endl;

    #include "readTableData.H"

    #include "createIOFields.H"

//     #include "createIOFieldsNOx.H"

   // Switch adjustTimeStep(runTime.controlDict().lookup("adjustTimeStep"));

    label PSRTableSize = interpolatedC.size() * zInterval.size() * tInterval.size() * pInterval.size();

    Info << "Table will include " << PSRTableSize << " elements, "
            << " pressure : " << pInterval.size()
            << ", temperature : " << tInterval.size()
            << ", mixture fraction : " << zInterval.size()
            << ", progress variable : " << interpolatedC.size() << endl;

//     label tableFileSize = zInterval.size() * z2Interval.size() * ChiInterval.size() * tInterval.size() * pInterval.size();

    {

        IOdictionary tableProperties
        (
            IOobject
            (
                "tableProperties",
                runTime.constant(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
                //,
                //false

            )
        );

        tableProperties.add("assumeMixingLine", assumeMixingLine);
        tableProperties.add("rhoInPvSource", false);
        tableProperties.add("includeFuelEvaporation", fLibrary->includeFuelEvaporation());
        tableProperties.add("TFuelMixingLine", tFuelMixingLine);
        tableProperties.add("cValues", interpolatedC);
        tableProperties.add("c2Values", scalarField(1,0));
        tableProperties.add("z2Values", z2Interval);
        tableProperties.add("zValues", zInterval);
        tableProperties.add("ChiInterval", ChiInterval);
        tableProperties.add("tValues", tInterval);
        tableProperties.add("pValues", pInterval);
        tableProperties.add("outputSpecies", outputSpeciesNames);
        tableProperties.add("stoichiometricMixtureFraction", fLibrary->stoichiometricMixtureFraction());

        tableProperties.add("outputSpeciesW", fLibrary->outputSpeciesW());

        OFstream dataStream(tablePath/"tableProperties");
        tableProperties.writeData(dataStream);
        tableProperties.regIOobject::write();

    }

    label GlobalIndex = 0;

    scalar ADFTableSize = pInterval.size() * tInterval.size() * ChiInterval.size();

    #include "createFields.H"
    #include "readCombustionProperties.H"
    #include "createZZ2Chi.H"

    scalar writeInterval = readScalar(runTime.controlDict().lookup("writeInterval"));
    
    Info << "pInterval: " << pInterval << endl;
    Info << "tInterval: " << tInterval << endl;
    Info << "ChiInterval: " << ChiInterval << endl;

    forAll(pInterval, ip)
    {

        scalar p0 = pInterval[ip];

        forAll(tInterval, it)
        {

            Info << "nP: " << ip << " nT: " << it << endl;
            scalar T0 = tInterval[it];
            Info << "P: " << p0 << " T: " << T0 << endl;
            bool ignitedFlamelet = false;
            Info << "before setInitialConditions" << endl;

            #include "setInitialConditions.H"

            #include "readTimeControls.H"
//             runTime.setTime(0, 0);
            
            #include "saveInitialConditions.H"

//             scalar curChi = 0;
            
            #include "createFlameletFields.H"

//             #include "setTimeStep.H"

            forAll(ChiInterval, ic)
            {

                scalar curChi = ChiInterval[ic];
                
                Info << "THomogeneous: " << THomogeneous << endl;

                if(tInterval[it] < THomogeneous)
                {
                    curChi = 0.0; 
                }

                runTime.setTime(0, 0);
                runTime.setEndTime(finalEndTime);
//WARNING
                /*
                {
                    #include "createFlamelets.H"
                    pAv = pInterval[ip];
//                     Info << "test" << endl;

                    #include "readVirtualFuelProperties.H"

                    #include "createOutputFiles.H"

                    #include "resetInitialConditions.H"

                    #include "initializeFlamelet.H"
                }*/


                #include "createFlamelets.H"
//                 pAv = pInterval[ip];

                #include "readVirtualFuelProperties.H"

                #include "createOutputFiles.H"

                #include "resetInitialConditions.H"

                #include "initializeFlamelet.H"

                #include "createFlameletFields.H"

                #include "createOutputVectors.H"
//                 #include "createOutputVectorsNOx.H"

                Info<< "\nStarting time loop\n" << endl;

                scalar timeIndex = 0;
                #include "createEquilibriumFields.H"
                #include "resetInitialConditions.H"
                #include "initializeFlamelet.H"

                Info << "Computing approximated diffusion flame (ADF) for p " << p0/1e5 << " bar"
                     << ", Tair " << T0 << " K"
                     << ", Chi " << curChi << " 1/s" << endl;

                scalarField COCO2RatioOld(closestZCells.size(), -GREAT);
                scalarField COCO2Ratio(closestZCells.size(), -GREAT);

                scalarField cValsAtZOld(closestZCells.size(), -GREAT);
                scalarField cValsAtZ(closestZCells.size(), -GREAT);

                scalar cIntegral = 0;
                scalar cIntegralOld = 0;

                bool convergedRun(false);
                
                scalarField flameletC(flamelets[0]->thermo().he().size(), 0.0);
                
                OFstream tolOut(args.path()/"outputData"/
                        "toll.Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(p0/1e5) +
                        "bar.T" + Foam::name(tInterval[it]) + "K.dat");

                mkDir(args.path()/"flamelets");
                word curFlameletName("Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(pInterval[ip]/1e5) + "bar.T" + Foam::name(tInterval[it]) + "K.dat");
                mkDir(args.path()/"flamelets"/curFlameletName);

                mkDir(args.path()/"convergenceCheck");

                OFstream convCheckOut(args.path()/"convergenceCheck"/
                        "convCheck.Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(pInterval[ip]/1e5) +
                        "bar.T" + Foam::name(tInterval[it]) + "K.dat");

                label nIterForOutput = writeInterval/runTime.deltaTValue();


                label curIterOutput = 0;
                label curIterOV = 0;
                bool updateOuput = true;

                label tmpSolverPerfDebug = solverPerformance::debug;
                solverPerformance::debug = 0;

                bool firstTimeStep = true;

                if(writeOutputData)
                {
                    volScalarField& TZ=flamelets[0]().thermo().T();
                    forAll(closestZCells, celli)
                    {
                        Info << "for Z = " << zInterval[celli] << ", T = " << TZ[closestZCells[celli]] << endl;
                    }
                }

                OFstream timeStatus(args.path()/"timeStatus.tkin");
                OFstream convergenceStatus(args.path()/"convergenceStatus.tkin");

                Info << "Time at start " << runTime.value() << ", dt = " << runTime.deltaTValue() << endl;

                if(tInterval[it] < TMinForChemistry)
                {
//                     Info << "in if statement" << endl;
                    #include "computec0.H"
                    #include "updateOutputVectors.H"
                    runTime++;
//                     #include "updateOutputVectors.H"
                }
                else
                {
//                     Info << "in else statement" << endl;
                    bool firstChi = true;

                    // fields for convergence
                    scalar oldhsFlameletIntegral = -GREAT;
                    scalar oldTFlameletIntegral = -GREAT;
                    scalar oldcFlameletIntegral = -GREAT;
                    scalar oldnormalizedCFlameletIntegral = -GREAT;

                    scalar minDtAbs = GREAT;
                    scalar minDtRel = GREAT;

                    scalar dtSet = initialTimeStep;
                    if(curChi < SMALL)
                    {
                        dtSet = deltaTHomogeneous;
                    }

                    scalar timeToNextOutputVectors = deltaTForOutputVectors;
                    scalar timeToNextOutputFiles = writeInterval;
//                     Info << "before while run" << endl;
                    while (runTime.run())
                    {
//                         Info << "Time = " << runTime.value() << endl;
                        runTime.setDeltaT(min(maxDeltaT, dtSet));

                        scalar maxC = 0;

                        const volScalarField& normalizedCFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("normalizedC"));

                        runTime++;

                        timeToNextOutputVectors -= runTime.deltaTValue();
                        timeToNextOutputFiles -= runTime.deltaTValue();
//                         Info << "pre time status" << endl;
                        timeStatus << runTime.value() << "; p = " << pInterval[ip] << "; T = " << tInterval[it] << "\t" << ", deltaT = " << runTime.deltaTValue() << endl;

                        if(tInterval[it] >= TMinForChemistry)
                        {
//                             Info << "TMinForChemistry <= "<< tInterval[it] << endl;
                            #include "solveFlamelets.H"
                        }

                        if(firstTimeStep)
                        {
//                             Info << "first timestep" << endl;
                            firstTimeStep = false;
                            #include "computec0.H"
                        }
                        
                        // WARNING
                        forAll(flameletC, celli)
                        {
//                             Info << "in flameletC" << endl;
                            gasHThermoPhysics flameletMixture = 0.0 * flamelets[0]->Y()[0][0] *  flamelets[0]->gasProperties()[0];
                            
                            forAll(flamelets[0]->Y(), ns)
                            {
                                flameletMixture += flamelets[0]->Y()[ns][celli] *  flamelets[0]->gasProperties()[ns];
                            }
                            
                            flameletC[celli] = -flameletMixture.Hf();
                            
                        } 
                        // END WARNING
                        convergenceStatus << runTime.value() << token::TAB;
                        forAll(closestZCells, zi)
                        {
                            label curCell = closestZCells[zi];
                            convergenceStatus << normalizedCFlamelet[curCell]  << token::TAB;
                        }
                        convergenceStatus << endl;

                        if(!convergedRun)
                        {
                            bool allOverPVConv = true;

                            for(label zi = 1; zi < closestZCells.size() - 1; zi++)
                            {
                                label curCell = closestZCells[zi];
                                if(normalizedCFlamelet[curCell] < PVForFullConvergence)
                                {
                                    allOverPVConv = false;
                                }
                            }
                            if(curIterOV == nIterForOutputVectors-1)
                            {
                                for(label zi = 1; zi < closestZCells.size() - 1; zi++)
                                {
                                    label curCell = closestZCells[zi];
                                }
                            }

                            if(allOverPVConv)
                            {
                                runTime.setEndTime(runTime.value());
                                convergedRun = true;
                            }
                        }

                        if
                        (
                            convergedRun == true
                            ||
                            updateOuput == true
                            ||
                            //curIterOV == nIterForOutputVectors-1
                            timeToNextOutputVectors < SMALL
                            ||
                            adjustTimeStep
                        )
                        {
                            //Info << "updating outputVectors at t = " << runTime.value() << " s, dt = " << runTime.deltaTValue() << endl;
                            curIterOV = 0;
                            updateOuput = false;
                            timeToNextOutputVectors = deltaTForOutputVectors;
                            #include "updateOutputVectors.H"
                            Info << "updated outputVectors at t = " << runTime.value() << " s, dt = " << runTime.deltaTValue() << endl;

                            const volScalarField& hsFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("h"));
                            const volScalarField& TFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("T"));
                            const volScalarField& cFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c"));
                            const volScalarField& c0Flamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c0"));
                            const volScalarField& cMaxFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("cMax"));

                            scalar totCInRange = 0;
                            scalar totCMaxInRange = 0;

                            const fvMesh& regionMesh = hsFlamelet.mesh();

//                             Info << "mesh.C(): " << mesh.C() << endl;
//                             forAll(mesh.C(), celli)
//                             {
//                                 Info << "mesh.C()["<<celli<<"].x() " << mesh.C()[celli].x() << endl;
//                             }
//                             forAll(regionMesh.C(), celli)
//                             {
//                                 Info << "regionMesh.C()["<<celli<<"].x() " << regionMesh.C()[celli].x() << endl;
//                             }

                                forAll(cMaxFlamelet, celli)
                                {
                                    //Info << "inside the for all... " << celli << endl;
                                    //Info << "cMaxFlamelet[" << celli << "] = " << cMaxFlamelet[celli] << endl;
                                    //Info << "c0Flamelet["<<celli<<"]" << c0Flamelet[celli] << endl;
                                    //Info << "regionMesh.C()["<<celli<<"].x() " << regionMesh.C()[celli].x() << endl;
                                    if
                                    (
    //                                     mesh.C()[celli].x() > 0.4 * stoichiometricMixtureFraction
    //                                     &&
    //                                     mesh.C()[celli].x() < 3.0 * stoichiometricMixtureFraction
                                       
                                        regionMesh.C()[celli].x() > 0.4 * stoichiometricMixtureFraction
                                        &&
                                        regionMesh.C()[celli].x() < 3.0 * stoichiometricMixtureFraction
                                    )
                                    {
                                        totCInRange += regionMesh.V()[celli] * cFlamelet[celli];
                                        totCMaxInRange += regionMesh.V()[celli] * (cMaxFlamelet[celli]-c0Flamelet[celli]);
                                    }
                                }
    // Info << "test7" << endl;
                                convCheckOut << runTime.value() << "\t"
                                                << fvc::domainIntegrate(normalizedCFlamelet).value() << "\t"
                                                << fvc::domainIntegrate(cFlamelet).value() << "\t"
                                                << fvc::domainIntegrate(hsFlamelet).value() << "\t"
                                                << fvc::domainIntegrate(TFlamelet).value() << "\t"
                                                << totCInRange << "\t"
                                                << totCMaxInRange << endl;

                        }
                        else
                        {
                            curIterOV++;
                        }

                        if
                        (
//                            curIterOutput == nIterForOutput-1
//                            ||
//                            adjustTimeStep
                            timeToNextOutputFiles < 0.0
                        )
                        {

                            timeToNextOutputFiles = writeInterval;
                            curIterOutput = 0;
                            volScalarField& TZ=flamelets[0]().thermo().T();


//                            Info << "Time " << runTime.value()*1000 << " ms, max T for flamelet is " << max(TZ).value() << " K" << ", min T is " << min(TZ).value()  << " K" <<  endl;

                            Info << "p " << p0/1e5 << " bar"
                                 << ", Tair " << T0 << " K"
                                 << ", Chi " << curChi << " 1/s" << ", time = " << runTime.value()*1e3 << " ms, deltaT = " << runTime.deltaTValue()*1e6 << " mus" 
                                 << ", max T for flamelet is " << max(TZ).value() << " K"
                                 << ", min T is " << min(TZ).value()  << " K" << endl;
                                 
                            if(writeOutputData)
                            {
                                OFstream ZTDiagram(args.path()/"flamelets"/curFlameletName/"ZTt"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                              //  OFstream CDiagram(args.path()/"flamelets"/curFlameletName/"C"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                                forAll(TZ, rifCelli)
                                {
                                 //   CDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << flamelets[0]->c()[rifCelli] + flamelets[0]->c0()[rifCelli]<< endl;
                                    ZTDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << TZ[rifCelli] << endl;
                                }
                            }
                        }
                        else
                        {
                            curIterOutput++;
                        }

                        //WARNING
                        /* {
                           const volScalarField& cFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c"));
                            const volScalarField& c0Flamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c0"));
                            const volScalarField& cMaxFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("cMax"));
                            const volScalarField& normalizedCFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("normalizedC"));
                            const volScalarField& Tflamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("T"));

                            minDtAbs = GREAT;
                            minDtRel = GREAT;

                            scalar ZatMinDtAbs = 0;
                            scalar ZatMinDtRel = 0;

                            if(max(normalizedCFlamelet).value() > 1e-8 && curChi > SMALL)
                            {
                                forAll(cFlamelet, celli)
                                {

                                    if
                                    (
                                        flamelets[0]->regionMesh().C()[celli].x() <= fLibrary->ZMaxForLibrary()
                                        &&
                                        flamelets[0]->regionMesh().C()[celli].x() >= fLibrary->ZMinForLibrary()
                                    )
                                    {

                                        scalar dcdt = mag(normalizedCFlamelet[celli]-normalizedCFlamelet.oldTime()[celli])/runTime.deltaTValue();

                                        scalar curCMaxAbs = normalizedCFlamelet.oldTime()[celli] + ATOL;
                                        scalar dcAbs = ATOL;
                                        scalar dtAbsToSet = (max(dcAbs,0))/(dcdt+SMALL);
                                        if(mag(dcAbs) > SMALL)
                                        {
                                            if(dtAbsToSet < minDtAbs)
                                            {
                                                minDtAbs = dtAbsToSet;
                                                ZatMinDtAbs = flamelets[0]->regionMesh().C()[celli].x();
                                            }
                                        }

                                        //if(normalizedCFlamelet[celli] < 0.01)
                                        {
                                            scalar curCMaxRelP = normalizedCFlamelet.oldTime()[celli]*(1.0 + RTOL);
                                            scalar curCMaxRelM = normalizedCFlamelet.oldTime()[celli]*(1.0 - RTOL);

//                                            scalar dcRel = max(0,(curCMaxRel - normalizedCFlamelet.oldTime()[celli]));

                                            scalar dcRel = curCMaxRelP - curCMaxRelM;
//                                            scalar dtRelToSet = (max(dcRel,0))/(dcdt+SMALL);
                                            scalar dtRelToSet = (max(dcRel,0))/(2.*dcdt+SMALL);

                                            if(mag(dcRel) > SMALL)
                                            {
                                                if(dtRelToSet < minDtRel)
                                                {
                                                    minDtRel = dtRelToSet;
                                                    ZatMinDtRel = flamelets[0]->regionMesh().C()[celli].x();
                                                }
                                            }
                                        }
                                    }

                                }

    //                            Info << "Relative time-step = " << minDtRel << endl;
    //                            Info << "Absolute time-step = " << minDtAbs << endl;

                                scalar maxDt = (1. + maxDtIncrement)*dtSet;
                                dtSet = min(minDtRel, minDtAbs);

                                dtSet = min(dtSet, maxDt);
                                dtSet = min(dtSet, maxDeltaT);

                                dtSet = max(dtSet, minDeltaT);


                            }


                        }*/
                        // END OF WARNING

                    }

                }

                timeStatus << runTime.value() << "; p = " << pInterval[ip] << "; T = " << tInterval[it] << endl;

                solverPerformance::debug = tmpSolverPerfDebug;

                #include "computecEnd.H"

                Info << "Igniting flamelet, p = " << pInterval[ip] << ", T = " << tInterval[it] << ", Chi = " << curChi << endl;

                #include "resetInitialConditions.H"
                #include "initializeFlamelet.H"

                flamelets[0]->ignite();

                #include "computecMax.H"
                #include "updateOutputVectorsAtEquilibrium.H"

                OFstream ZTDiagram(args.path()/"flamelets"/curFlameletName/"equilibrium.ZTt"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                volScalarField& TZ=flamelets[0]().thermo().T();
                OFstream ZCDiagram(args.path()/"flamelets"/curFlameletName/"equilibrium.ZCt"+Foam::name(runTime.value()*1000.0)+"ms.dat");
             //   OFstream ZCMaxDiagram(args.path()/"flamelets"/curFlameletName/"equilibrium.ZCMaxt"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                //WARNING
                forAll(flameletC, celli)
                {
                    gasHThermoPhysics flameletMixture = 0.0 * flamelets[0]->Y()[0][0] *  flamelets[0]->gasProperties()[0];
                            
                    forAll(flamelets[0]->Y(), ns)
                    {
                        flameletMixture += flamelets[0]->Y()[ns][celli] *  flamelets[0]->gasProperties()[ns];
                    }
                            
                    flameletC[celli] = -flameletMixture.Hf();
                            
                }
               // scalarField cMaxFlameletTRIF = flamelets[0]->cMax();
                forAll(TZ, rifCelli)
                {
                    ZTDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << TZ[rifCelli] << endl;
                    ZCDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << flameletC[rifCelli] << endl;
                 //   ZCMaxDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << flamelets[0]->cMax()[rifCelli] << endl;
                }
                // END OF WARNING

                #include "makeADFTable.H"

                forAll(tableData, i)
                {
                    Info << tableData[i].name() << ", max = " << max(tableData[i]) << ", min = " << min(tableData[i]) << endl;
                }

                GlobalIndex++;

                Info << "Table generation is at " << scalar(GlobalIndex) / scalar(ADFTableSize) * 100. << "%\n" << endl;
                Info << "ClockTime = " << runTime.elapsedClockTime() << " s" << nl << endl;

            }
        }
    }

    Info<< "Finised ADF table generation in = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    forAll(tableData, i)
    {
        Info << "Name = " << tableData[i].name() << ", max = " << max(tableData[i]) << ", min = " << min(tableData[i]) << endl;
        tableData[i].write();
    }

    Info << "ADF table written" << endl;


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //


