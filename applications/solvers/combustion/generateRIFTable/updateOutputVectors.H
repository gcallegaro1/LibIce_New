
//if(Pstream::master() || !Pstream::parRun())
{
    forAll(outputData, odi)
    {
        forAll(outputData[odi], zi)
        {
            forAll(outputData[odi][zi], z2i)
            {
                outputData[odi][zi][z2i].setSize(timeIndex+1);
            }
        }
    }
}

curFileIndex = 0;

forAll(zInterval, zi)
{

    Z = zInterval[zi];
    Z.correctBoundaryConditions();

    scalar maxZ2 = zInterval[zi]*(1.0 - zInterval[zi]);

    forAll(z2Interval, z2i)
    {

        Z2 = z2Interval[z2i]*maxZ2;
        Z2.correctBoundaryConditions();

        PtrList<volScalarField> Ytemp(Y.size());
        forAll(Ytemp, ns)
        {
            Ytemp.set
            (
                ns,
                new volScalarField(Y[ns])
            );
            forAll(Ytemp[ns], celli)
            {
                Ytemp[ns][celli] = 0.0;
            }
            Ytemp[ns].correctBoundaryConditions();
            Y[ns] = Ytemp[ns];
        }

        volScalarField sootTemp = sootCFD;
        volScalarField nsootTemp = nsootCFD;
        volScalarField fvTemp = fvCFD;

        forAll(sootCFD, celli)
        {
            sootCFD[celli] = 0.0;
            nsootCFD[celli] = 0.0;
            fvCFD[celli] = 0.0;
        }
        sootCFD.correctBoundaryConditions();
        nsootCFD.correctBoundaryConditions();
        fvCFD.correctBoundaryConditions();

        PtrList<volScalarField> YtempOutput(Youtput.size());
        forAll(YtempOutput, ns)
        {
            YtempOutput.set
            (
                ns,
                new volScalarField(Youtput[ns])
            );
            forAll(YtempOutput[ns], celli)
            {
                YtempOutput[ns][celli] = 0.0;
            }
            YtempOutput[ns].correctBoundaryConditions();
            Youtput[ns] = YtempOutput[ns];
        }

        forAll(c, celli)
        {
            c[celli] = 0.0;
        }
        c.correctBoundaryConditions();

        for(label nf = 0; nf < nFlamelets; nf++)
        {

            if
            (
                nf == 0
                ||
                (nf > 0 && activeFlamelets[nf])
            )
            {

                if(!Pstream::parRun())
                {

                    Info << "Updating chemical composition for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;

                    flamelets[nf]().updateChemicalCompositionVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDF[zi][z2i],
                        betaPDF[zi][z2i],
                        Ytemp,
                        YtempOutput,
                        sdr[nf]().ChiSt(),
                        sootTemp,
                        nsootTemp,
                        fvTemp,
                        outputSpecies,
                        fuelName,
                        cFuel,
                        hFuel,
                        oFuel,
                        nFuel,
                        stoichiometricMixtureFraction
                    );
                }
                else
                {

                    Info << "Updating chemical composition for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;

                    flamelets[nf]().updateChemicalCompositionParallelVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDF[zi][z2i],
                        betaPDF[zi][z2i],
                        Ytemp,
                        YtempOutput,
                        sdr[nf]().ChiSt(),
                        sootTemp,
                        nsootTemp,
                        fvTemp,
                        outputSpecies,
                        fuelName,
                        cFuel,
                        hFuel,
                        oFuel,
                        nFuel,
                        stoichiometricMixtureFraction
                    );
                }

                forAll(Y, ns)
                {
                    Y[ns] += If[nf] * Ytemp[ns];
                }

                forAll(Youtput, no)
                {
                    Youtput[no] += If[nf] * YtempOutput[no];
                }

                sootTemp.correctBoundaryConditions();
                sootCFD += If[nf] * sootTemp;
                sootCFD.correctBoundaryConditions();

                nsootTemp.correctBoundaryConditions();
                    nsootCFD += If[nf] * nsootTemp;
                nsootCFD.correctBoundaryConditions();

                fvTemp.correctBoundaryConditions();
                fvCFD += If[nf] * fvTemp;
                fvCFD.correctBoundaryConditions();

            }

        }



        if(whatToTabulate == "h298")
        {

            gasHThermoPhysics realMixture = 0.0 * Y[0][0] *  gasProperties[0];

            forAll(Y, ns)
            {
               realMixture += Y[ns][0] *  gasProperties[ns];
            }

            c = -realMixture.Hf();
        }   
        else
        {
            FatalErrorIn(args.executable()) << " RIF table only supports h298 for tabulation" << endl;
        }     


        c.correctBoundaryConditions();

        if(Pstream::master() || !Pstream::parRun())
        {

            if(c[0] > maxC0[zi][z2i])
            {
                maxC0[zi][z2i] = c[0];
            }

            Info << "time index is " << timeIndex << ", zi = " << zi << ", z2i = " << z2i << ", size is " << outputData[PSRtableTimeOrder::time][zi][z2i].size() << endl;

            outputData[PSRtableTimeOrder::time][zi][z2i][timeIndex] = runTime.value();

            outputData[PSRtableTimeOrder::p][zi][z2i][timeIndex] = thermo.p()[0];
            outputData[PSRtableTimeOrder::T][zi][z2i][timeIndex] = thermo.T()[0];

            outputData[PSRtableTimeOrder::Z][zi][z2i][timeIndex] = Z[0];
            outputData[PSRtableTimeOrder::c][zi][z2i][timeIndex] = c[0] - c0[zi][z2i];
            outputData[PSRtableTimeOrder::cDot][zi][z2i][timeIndex] = 0;
            outputData[PSRtableTimeOrder::fuel][zi][z2i][timeIndex] = Y[fuelIndex][0];
            outputData[PSRtableTimeOrder::CO2][zi][z2i][timeIndex] = Y[co2Index][0];
            outputData[PSRtableTimeOrder::H2O][zi][z2i][timeIndex] = Y[h2oIndex][0];
            outputData[PSRtableTimeOrder::O2][zi][z2i][timeIndex] = Y[o2Index][0];
            outputData[PSRtableTimeOrder::N2][zi][z2i][timeIndex] = Y[n2Index][0];
            outputData[PSRtableTimeOrder::CO][zi][z2i][timeIndex] = Y[coIndex][0];
            outputData[PSRtableTimeOrder::H2][zi][z2i][timeIndex] = Y[h2Index][0];

            volScalarField Tfl = flamelets[0]->thermo().T();

            Info << "t = " << runTime.value() << ", CO2 = " << Y[co2Index][0]
                    << ", absc = " << c[0] - c0[zi][z2i]
                    << ", c = " << c[0]
                    << ", c0 = " << c0[zi][z2i]
                    << ", eqc = " << equilibriumC[zi][z2i]
                    << ", T = " << Tfl[closestZCells[zi]] << endl;




            

            forAll(Youtput, kk)
            {
                outputData[PSRtableTimeOrder::END_ + kk][zi][z2i][timeIndex] = Youtput[kk][0];

            }

            outputData[outputData.size()-1][zi][z2i][timeIndex] = 0;
            
            if(writeOutputData)
            {
                rifDataFiles[curFileIndex] << runTime.value() << token::TAB                                                //12  
                                <<  outputData[PSRtableTimeOrder::END_ + 1][zi][z2i][timeIndex]/16 - outputData[PSRtableTimeOrder::END_ + 1][zi][z2i][0]/16 << token::TAB                                 //1
                                << outputData[PSRtableTimeOrder::c][zi][z2i][timeIndex] << token::TAB       //2    
                                << outputData[PSRtableTimeOrder::fuel][zi][z2i][timeIndex] << token::TAB    //3
                                << outputData[PSRtableTimeOrder::CO2][zi][z2i][timeIndex] << token::TAB     //4
                                << outputData[PSRtableTimeOrder::H2O][zi][z2i][timeIndex] << token::TAB     //5
                                << outputData[PSRtableTimeOrder::O2][zi][z2i][timeIndex] << token::TAB      //6
                                << outputData[PSRtableTimeOrder::N2][zi][z2i][timeIndex] << token::TAB      //7
                                << outputData[PSRtableTimeOrder::CO][zi][z2i][timeIndex] << token::TAB      //8
                                << outputData[PSRtableTimeOrder::H2][zi][z2i][timeIndex] << token::TAB      //9
                                << c[0] - c0[zi][z2i] << token::TAB                                         //10
                                << c[0] << token::TAB                                                       //11
                                << c0[zi][z2i] << token::TAB                                                //12  
                                << equilibriumC[zi][z2i] << token::TAB                                      //13
                                << Tfl[closestZCells[zi]] << token::TAB                                           //14 
                                 << outputData[PSRtableTimeOrder::END_ + 0][zi][z2i][timeIndex] << token::TAB       //2    
                                << outputData[PSRtableTimeOrder::END_ + 1][zi][z2i][timeIndex] << token::TAB    //3
                                << outputData[PSRtableTimeOrder::END_ + 2][zi][z2i][timeIndex] << token::TAB     //4
                                << outputData[PSRtableTimeOrder::END_ + 3][zi][z2i][timeIndex] << token::TAB     //5
                                << outputData[PSRtableTimeOrder::END_ + 4][zi][z2i][timeIndex] << token::TAB      //6
                                << outputData[PSRtableTimeOrder::END_ + 5][zi][z2i][timeIndex] << token::TAB      //7
                                << outputData[PSRtableTimeOrder::END_ + 6][zi][z2i][timeIndex] << token::TAB      //8
                                << outputData[PSRtableTimeOrder::END_ + 7][zi][z2i][timeIndex] << token::TAB      //9
                                << outputData[PSRtableTimeOrder::END_ + 8][zi][z2i][timeIndex] << token::TAB                                         //10
                                << outputData[PSRtableTimeOrder::END_ + 9][zi][z2i][timeIndex] << token::TAB                                                       //11
                                << outputData[PSRtableTimeOrder::END_ + 10][zi][z2i][timeIndex] <<  endl;                             
            }
                                        
            curFileIndex++;                            
        }
    }
}


timeIndex++;
