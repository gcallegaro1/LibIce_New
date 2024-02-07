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
#include "NOxLibrary.H"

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


    #include "readTableData.H"

    #include "createIOFields.H"

    label PSRTableSize = interpolatedC.size() * zInterval.size() * tInterval.size() * pInterval.size();

    Info << "Table will include " << PSRTableSize << " elements, "
            << ", pressure : " << pInterval.size()
            << ", temperature : " << tInterval.size()
            << ", mixture fraction : " << zInterval.size()
            << ", progress variable : " << interpolatedC.size() << endl;

    label tableFileSize = zInterval.size() * z2Interval.size() * ChiInterval.size() * tInterval.size() * pInterval.size();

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
    label computedConditions = 0;

    #include "createFields.H"
    #include "readCombustionProperties.H"
    #include "createZZ2Chi.H"

    scalar writeInterval = readScalar(runTime.controlDict().lookup("writeInterval"));
    
    forAll(pInterval, ip)
    {

        scalar p0 = pInterval[ip];

        forAll(tInterval, it)
        {

            scalar T0 = tInterval[it];

            bool ignitedFlamelet = false;

            #include "setInitialConditions.H"

            #include "readTimeControls.H"
            runTime.setTime(0, 0);
            #include "createFlamelets.H"

            #include "readVirtualFuelProperties.H"

            if(!virtualFuel)
            {
                FatalErrorIn("Virtual fuel option must be enabled") << abort(FatalError);
            }

            #include "saveInitialConditions.H"

            #include "initializeFlamelet.H"
            scalar stoichMixtureFraction
            (
                readScalar(combustionProperties.lookup("stoichiometricMixtureFraction"))
            );
            scalar ZMinForConverge =  equivMinForConverge/(equivMinForConverge - 1.0 + 1.0/stoichMixtureFraction);
            scalar ZMaxForConverge =  equivMaxForConverge/(equivMaxForConverge - 1.0 + 1.0/stoichMixtureFraction);

          //  scalarField hFlamelet0 = flamelets[0]->thermo().he();
           // scalarField hFlameletBurn = flamelets[0]->thermo().he();
           // scalarField adiabaticFlameTemperatureIgnited(flamelets[0]->thermo().he().size(), 0);
           // volScalarField TFlamelet0 = flamelets[0]->thermo().T();

           /* if(!ignitedFlamelet)
            {
                ignitedFlamelet = true;
                #include "igniteFlamelet.H"
            }*/

            scalar curChi = 0;

            #include "createFlameletFields.H"
            #include "createFlameletFieldsForLibrary.H"
            #include "createEquilibriumFields.H"

            #include "computec0.H"
            
            labelList cellIndexAtZ(zInterval.size(), -1);

            forAll(cellIndexAtZ, kk)
            {
                vector toFind(zInterval[kk], 0, 0);
                cellIndexAtZ[kk] = flamelets[0]->regionMesh().findCell(toFind);
            }
           // scalarField flameletC0(flamelets[0]->thermo().he().size(), 0.0);
          //  scalarField flameletIgnitedC(flamelets[0]->thermo().he().size(), 0.0);
            scalarField flameletC(flamelets[0]->thermo().he().size(), 0.0);
          /*  forAll(flameletC0, celli)
            {
 
                gasHThermoPhysics flameletMixture = 0.0 * flamelets[0]->Y()[0][0] / flamelets[0]->gasProperties()[0].W() *  flamelets[0]->gasProperties()[0];
                            
                forAll(flamelets[0]->Y(), ns)
                {
                    flameletMixture += flamelets[0]->Y()[ns][celli] / flamelets[0]->gasProperties()[ns].W() *  flamelets[0]->gasProperties()[ns];
                }
                            
                flameletC0[celli] = -flameletMixture.Hc();
                
            }*/
            //Info << "Maximum c0 from species - Maximum c0 directly from table: "<< max(flameletC0) - max(c0Flamelet).value() << endl;
            //Info << "Minimum c0 from species - Minimum c0 directly from table: "<< min(flameletC0) - min(c0Flamelet).value() << endl;//20 / 1e6
            
            if(!ignitedFlamelet)
            {
                ignitedFlamelet = true;
                #include "igniteFlamelet.H"
                Info << "Flamelet ignited" << endl;
            }
            
            {

                forAll(cellIndexAtZ, ii)
                {
                    label curCell = cellIndexAtZ[ii];
                    if(curCell  > -1)
                    {

                        Info << "After ignition, Z = " << flamelets[0]->regionMesh().C()[curCell].x() << ", T = " << flamelets[0]->thermo().T()[curCell]
                                    << nl << " CO = " << flamelets[0]->thermo().composition().Y("CO")[curCell] << "\n"
                                    << " CO2 = " << flamelets[0]->thermo().composition().Y("CO2")[curCell] << "\n"
                                    << " H2O = " << flamelets[0]->thermo().composition().Y("H2O")[curCell] << "\n"
                                    << " O2 = " << flamelets[0]->thermo().composition().Y("O2")[curCell] << "\n"
                                    << " N2 = " << flamelets[0]->thermo().composition().Y("N2")[curCell] << "\n"
                                    << " fuel = " << flamelets[0]->thermo().composition().Y(fuelName)[curCell] << endl;

                    }
                }
                
           /*     forAll(flameletIgnitedC, celli)
                {

                    gasHThermoPhysics flameletMixture = 0.0 * flamelets[0]->Y()[0][0] / flamelets[0]->gasProperties()[0].W() *  flamelets[0]->gasProperties()[0];
                            
                    forAll(flamelets[0]->Y(), ns)
                    {
                        flameletMixture += flamelets[0]->Y()[ns][celli] / flamelets[0]->gasProperties()[ns].W() *  flamelets[0]->gasProperties()[ns];
                    }
                            
                    flameletIgnitedC[celli] = -flameletMixture.Hc();
                }
                Info << "Maximum cMax from species - Maximum cMax directly from table: "<< max(flameletIgnitedC) - max(cMaxFlamelet).value() << endl;
                Info << "Minimum cMax from species - Minimum cMax directly from table: "<< min(flameletIgnitedC) - min(cMaxFlamelet).value() << endl;*/
                mkDir(args.path()/"flamelets");
                OFstream CMaxDiagram(args.path()/"flamelets"/"CMax.dat");
              //  OFstream CMaxYDiagram(args.path()/"flamelets"/"CMaxY.dat");//!!!
                OFstream CMinDiagram(args.path()/"flamelets"/"CMin.dat");
                forAll(flamelets[0]->thermo().T(), rifCelli)
                {
                    CMaxDiagram << flamelets[0]->regionMesh().C()[rifCelli].x() << "\t" << cMaxFlamelet[rifCelli] << endl;
                    CMinDiagram << flamelets[0]->regionMesh().C()[rifCelli].x() << "\t" << c0Flamelet[rifCelli] << endl;
                  //  CMaxYDiagram << flamelets[0]->regionMesh().C()[rifCelli].x() << "\t" << flameletIgnitedC[rifCelli] << endl;
                }

                #include "computeEquilibriumC.H"

            }
            //bool noCombustionPreChist = false;
            forAll(ChiInterval, ic)
            {
                
                Info << "createOutputFiles" << endl;

                #include "createOutputFiles.H"

                Info << "initializeFlamelet" << endl;
                #include "resetInitialConditions.H"

                #include "initializeFlamelet.H"

                Info << "createFlameletFields" << endl;

                #include "createFlameletFields.H"
                #include "createFlameletFieldsForLibrary.H"

                Info << "createOutputVectors" << endl;

                #include "createOutputVectors.H"

                Info << "nStarting" << endl;

                Info<< "\nStarting time loop\n" << endl;
                
                bool convergedRun(false);
                bool allOverPVConv = true;
                
                runTime.setTime(0, 0);
                runTime.setEndTime(finalEndTime);
                scalar timeToNextOutputFiles = writeInterval;
                scalar timeToNextOutputVectors = deltaTForOutputVectors;
                bool updateOuput = true;
                
                scalar cIntegral = 0.0;
                scalar cIntegralOld = 0.0;
                scalar maxTFlamelet = max(TFlamelet0).value();
                scalar maxTFlameletOld = maxTFlamelet;
                scalarField flameletCOld = c0Flamelet;
                scalarField TflameletOld(TFlamelet0);
                
                word curFlameletName("Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(p0/1e5) + "bar.T" + Foam::name(tInterval[it]) + "K.dat");
                mkDir(args.path()/"flamelets"/curFlameletName);

                scalar timeIndex = 0;
                scalar findConvergedTime = 0.0;
                OFstream convergedTime(args.path()/"convergedTime.dat");
                #include "updateOutputVectors.H"

                scalar curChi = ChiInterval[ic];

                Info << "Calculating flamelet " << computedConditions+1 << "/" << ADFTableSize << ": p = " << p0/1e5 << " bar; T = " << T0 << " K, Chi = " << curChi << " 1/s" << endl;

                while (runTime.run())
                {
                    runTime++;
                    findConvergedTime = runTime.value();
                    Info<< "Time = " << runTime.timeName() << nl << endl;
                    timeToNextOutputFiles -= runTime.deltaTValue();
                    timeToNextOutputVectors -= runTime.deltaTValue();
                    
                    if (curChi > 0)
                    {
                        #include "solveFlamelets.H"
                    }
                    else
                    {
                        #include "solveFlameletsTRIF.H"
                    }
                    /* if(!useAutomaticExtinction)
                    {
                        if (curChi > 0)
                        {
                            #include "solveFlamelets.H"
                        }
                        else
                        {
                            #include "solveFlameletsTRIF.H"
                        }
                    }
                    else
                    {
                        if(!noCombustionPreChist)
                        {
                            if (curChi > 0)
                            {
                                #include "solveFlamelets.H"
                            }
                            else
                            {
                                #include "solveFlameletsTRIF.H"
                            }
                        }
                    }*/
                    
                    if(abs(flamelets[0]->thermo().p()[0] - p0) > SMALL)
                    {
                        FatalErrorIn("Pressure in the flamelet domain should equal to the given value") << abort(FatalError);
                    }

                    forAll(flameletC, celli)
                    {
                        gasHThermoPhysics flameletMixture = 0.0 * flamelets[0]->Y()[0][0]  *  flamelets[0]->gasProperties()[0];
                            
                        forAll(flamelets[0]->Y(), ns)
                        {
                            flameletMixture += flamelets[0]->Y()[ns][celli] *  flamelets[0]->gasProperties()[ns];
                        }
                            
                        flameletC[celli] = -flameletMixture.Hf();
                            
                    }
                    
                    if(!convergedRun)
                    {
                      /*  if
                        (
                            flamelets[0]->regionMesh().C()[celli].x() >= 0.2 * stoichMixtureFraction
                            &&
                            flamelets[0]->regionMesh().C()[celli].x() <= 5 * stoichMixtureFraction
                        )*/
                        {
                            forAll(flameletC, celli)
                            {
                                if((flameletC[celli] - c0Flamelet[celli]) / (cMaxFlamelet[celli] - c0Flamelet[celli] + SMALL) < PVForFullConvergence)
                                {
                                    allOverPVConv = false;
                                }
                            }
                        }

                        if(allOverPVConv)
                        {
                            runTime.setEndTime(runTime.value());
                            convergedRun = true;
                        }
                    }
                    
                   // scalarField TFlamelet(flamelets[0]->thermo().T());
                    if(useAutomaticConvergence)
                    {

                        maxTFlamelet = max(TFlamelet).value();
                        cIntegral = 0.0;
                        scalar cMaxIntegral = 0.0;
                        
                        if(curChi == 0)
                        {
                            ZMinForConverge = max(fLibrary->zInterval()[1], fLibrary->ZMinForLibrary());
                            ZMaxForConverge = min(fLibrary->zInterval()[zInterval.size()-2],fLibrary->ZMaxForLibrary());
                        }
                        
                        const fvMesh& regionMesh = flamelets[0]->thermo().T().mesh();
                        forAll(flameletC, celli)
                        {
                            if
                            (
                                flamelets[0]->regionMesh().C()[celli].x() >= ZMinForConverge
                                &&
                                flamelets[0]->regionMesh().C()[celli].x() <= ZMaxForConverge
                            )
                            {
                                cIntegral += max(flameletC[celli] - c0Flamelet[celli], 0) * regionMesh.V()[celli];
                                cMaxIntegral += max(cMaxFlamelet[celli] - c0Flamelet[celli], 0) * regionMesh.V()[celli];
                            }
                        }
                        
                        Info <<"cIntegral:" << cIntegral << endl;
                        Info <<"cMaxIntegral:" << cMaxIntegral << endl;

                        bool noCombustion = true;
                        forAll(TFlamelet, celli)
                        {
                            if(TFlamelet[celli] - TFlamelet0[celli] > minDTempForIgnition)
                            {
                                noCombustion = false;
                            }
                        }
                        if(!noCombustion)
                        {
                            if(curChi > 0)
                            {
                                if(abs(maxTFlamelet-maxTFlameletOld) < tollMaxTflamelet && abs(cIntegral - cIntegralOld) < tollCIntegral)
                                {
                                    bool convergeOverChi = true;
                                    const volScalarField& ChiFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("Chi0"));
                                    forAll(flameletC, celli)
                                    {
                                        if(ChiFlamelet[celli] > SMALL)
                                        {
                                            if((flameletC[celli] - c0Flamelet[celli])/(cMaxFlamelet[celli]-c0Flamelet[celli] + SMALL) < PVForFullConvergence)
                                            {
                                                convergeOverChi = false;
                                            }
                                        }
                                    }
                                    if (convergeOverChi)
                                    {
                                        Info << "Calculation is automatically converged at time: "<< runTime.value()*1000 << "ms" << "\n" << "Maximum temperature reaches: " << maxTFlamelet << "K"<<endl;;
                                        runTime.setEndTime(runTime.value());
                                        convergedRun = true;
                                    }
                                }
                            }
                            else
                            {
                                if(cIntegral/(cMaxIntegral+SMALL) > 0.99)
                                {
                                    Info << "Calculation is automatically converged at time: "<< runTime.value()*1000 << "ms" << "\n" << "Maximum temperature reaches: " << maxTFlamelet << "K"<<endl;
                                    runTime.setEndTime(runTime.value());
                                    convergedRun = true;
                                }
                            }
                        }
                        
                      /*  if((runTime.endTime() - runTime.value() < SMALL)  && noCombustion)
                        {
                            noCombustionPreChist = true;
                        }*/
                            
                    }
                        
                    maxTFlameletOld = maxTFlamelet;
                    cIntegralOld = cIntegral;
                    
                    if(!updateOuput)
                    {
                       
                       forAll(TFlamelet, celli)
                       {
                           scalar deltaTemp = TFlamelet[celli] - TflameletOld[celli];
                           if (deltaTemp > deltaTempForOutputVectors)
                           {
                               updateOuput = true;
                           }
                       }
                       
                    }
                        

                    if
                    (
                        convergedRun == true
                        ||
                        updateOuput == true
                        ||
                        timeToNextOutputVectors < SMALL

                    )
                    { 
                        #include "updateOutputVectors.H"
                        updateOuput = false;
                        timeToNextOutputVectors = deltaTForOutputVectors;
                        flameletCOld = flameletC;
                        TflameletOld = TFlamelet;
                    }

                    if
                    (
//                            curIterOutput == nIterForOutput-1
//                            ||
//                            adjustTimeStep
                        convergedRun
                        ||
                        timeToNextOutputFiles < SMALL

                    )
                    {

                        timeToNextOutputFiles = writeInterval;
                       // curIterOutput = 0;
                        volScalarField& TZ=flamelets[0]().thermo().T();


                        Info << "Time " << runTime.value()*1000 << " ms, max T for flamelet is " << max(TZ).value() << " K" << ", min T is " << min(TZ).value()  << " K" <<  endl;

                        if(writeOutputData)
                        {
                            OFstream ZTDiagram(args.path()/"flamelets"/curFlameletName/"ZTt"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                            OFstream CDiagram(args.path()/"flamelets"/curFlameletName/"C"+Foam::name(runTime.value()*1000.0)+"ms.dat");
                            forAll(TZ, rifCelli)
                            {
                                CDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << flameletC[rifCelli] << endl;
                                ZTDiagram << TZ.mesh().C()[rifCelli].x() << "\t" << TZ[rifCelli] << endl;
                            }
                        }
                    }
                    
                    runTime.write();
                    

                    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
                        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
                        << nl << endl;
                }

                #include "addEquilibriumValues.H"

                #include "makeRIFTable.H"

            }
        }
    }

    Info << "Writing table" << endl;
    forAll(tableData, i)
    {
        OFstream dataStream(tablePath/tableData[i].name());
        tableData[i].writeData(dataStream);
        tableData[i].write();
    }
    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //


