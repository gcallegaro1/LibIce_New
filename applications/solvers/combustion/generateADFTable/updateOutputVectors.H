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
/*
{
    forAll(outputNOxData, odi)
    {
        forAll(outputNOxData[odi], zi)
        {
            forAll(outputNOxData[odi][zi], z2i)
            {
                outputNOxData[odi][zi][z2i].setSize(timeIndex+1);
            }
        }
    }
}*/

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

        //updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);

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
        /*
        volScalarField YtempForNOx("NOxTemp",NOx);
        forAll(NOx, celli)
        {
            NOx[celli] = 0.0;
        }
        //NOx.internalField() = 0.0;
        NOx.correctBoundaryConditions();*/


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
           // YtempOutput[ns].internalField() = 0.0;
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
/*
                    Info << "z = " << Z[0] << ", Z2 = " << Z2[0]
                        << ", alpha = " << alphaPDF[zi][z2i][0] << ", beta = " << betaPDF[zi][z2i][0]
                        << ", seg = " << z2Interval[z2i] << endl;
*/
//                     Info << "Updating chemical composition for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;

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

//                 if(computeNOx)
//                 {
// 
//                     flamelets[nf]().getAverageMassFraction
//                     (
//                         Z,
//                         Z2,
//                         alphaPDF[zi][z2i],
//                         betaPDF[zi][z2i],
//                         YtempForNOx,
//                         "NOx"+Foam::name(nf)
//                     );
// 
//                     YtempForNOx.correctBoundaryConditions();
//                     NOx += If[nf]*YtempForNOx;
//                     NOx.correctBoundaryConditions();
//                 }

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
            
//             Info << "time index is " << timeIndex << ", zi = " << zi << ", z2i = " << z2i << ", size is " << outputData[PSRtableTimeOrder::time][zi][z2i].size() << endl;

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

            forAll(Youtput, kk)
            {
                outputData[PSRtableTimeOrder::END_ + kk][zi][z2i][timeIndex] = Youtput[kk][0];
            }

            outputData[outputData.size()-1][zi][z2i][timeIndex] = 0;

            volScalarField normalizedC(flamelets[0]->regionMesh().lookupObject<volScalarField>("normalizedC"));

            volScalarField cFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c"));
            scalar cIntegral = fvc::domainIntegrate(cFlamelet).value();

            volScalarField maxCFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("cMax"));
            volScalarField minCFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("c0"));

            scalar cMaxIntegral = fvc::domainIntegrate(maxCFlamelet-minCFlamelet).value();

            if(writeOutputData)
            {
                rifDataFiles[curFileIndex] << runTime.value() << token::TAB                                 //1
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
                                << cMax[zi][z2i] << token::TAB                                              //13
                                << Tfl[closestZCells[zi]] << token::TAB // << endl;                        //14
                                << cIntegral/cMaxIntegral << token::TAB // << endl;                        //15
                                << max(Tfl.internalField()) << token::TAB; // << endl;                        //16
            }



//             if(computeNOx)
//             {
//                 outputNOxData[NOxOrder::noxTime][zi][z2i][timeIndex] = runTime.value();
//                 outputNOxData[NOxOrder::maxNOx][zi][z2i][timeIndex] = 0.0;
//                 outputNOxData[NOxOrder::pvNOx][zi][z2i][timeIndex] = NOx[0];
//                 rifDataFiles[curFileIndex] << NOx[0];                //16
//             }

            if(writeOutputData)
            {
                rifDataFiles[curFileIndex] << endl;
            }
            curFileIndex++;

        }
    }
}


timeIndex++;
