

{
    curFileIndex = 0;

    forAll(zInterval, zi)
    {

        forAll(z2Interval, z2i)
        {


            Info << "updating table for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << ", Chi = " << curChi << ", T = " << tInterval[it] << ", p = " << pInterval[ip] <<  endl;

            bool homogeneous = (z2Interval[z2i] < SMALL || curChi < SMALL || tInterval[it] < TMinForFlamelet);

            if(!useHomogeneousTable)
            {
                homogeneous = false;
            }
            scalar maxPV = max(outputData[PSRtableTimeOrder::c][zi][z2i]) + c0[zi][z2i];
            scalar minPV = c0[zi][z2i];
            
            //Info << "max PV = " << max(outputData[PSRtableTimeOrder::c][zi][z2i]) << ", cMax = " << cMax[zi][z2i] << ", c0 = " << c0[zi][z2i] << endl;

            outputData[PSRtableTimeOrder::cDot][zi][z2i] /= (max(outputData[PSRtableTimeOrder::c][zi][z2i])+SMALL);

            if(maxPV > SMALL)
            {
                pv.normalize(outputData[PSRtableTimeOrder::c][zi][z2i]);
            }

            scalarField interpolatedCdot(interpolatedC.size(),0);
            PtrList<scalarField> interpolatedVirtualY(nVirtualSpecies);
            forAll(interpolatedVirtualY, i)
            {
                interpolatedVirtualY.set
                (
                    i,
                    new scalarField(interpolatedC.size(),0)
                );
            }

            PtrList<scalarField> interpolatedOutputY(nOutputSpecies);
            forAll(interpolatedOutputY, i)
            {
                interpolatedOutputY.set
                (
                    i,
                    new scalarField(interpolatedC.size(),0)
                );
            }

            scalarField interpolatedSh(interpolatedC.size(), 0);

            scalarField timeAtCValues(interpolatedC.size(), 0);
            scalarField rhoAtCValues(interpolatedC.size(), 1);

            scalarField interpolatedT(interpolatedC.size(), 0);

            if(!homogeneous)
            {
                interpolatedT = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::T][zi][z2i]);
                timeAtCValues = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::time][zi][z2i]);
            }

            bool endCombustion = false;
            scalar tec;
            scalar ddTec;

            forAll(outputData[PSRtableTimeOrder::c][zi][z2i], kk)
            {
                if
                (
                    !endCombustion
                    &&
                    (outputData[PSRtableTimeOrder::c][zi][z2i][kk] > (1.0 - 1e-6))
                )
                {
                    tec = outputData[PSRtableTimeOrder::time][zi][z2i][kk];
                    endCombustion = true;
                }
            }

            scalar deltaTemperature = (T[0] - T0);

            scalar endComb = true;

            if
            (
                mag(deltaTemperature) < 10
                ||
                deltaTemperature < 0
            )
            {
                endComb = false;
            }

            if(!homogeneous)
            {

                for(label kk = 1; kk < interpolatedCdot.size(); kk++)
                {

                    if
                    (
                        maxPV > SMALL
                        &&
                        zInterval[zi] > SMALL
                        &&
                        zInterval[zi] < 1.0 - SMALL
                    )
                    {
                        if
                        (
                            mag(deltaTemperature) < 10
                            ||
                            deltaTemperature < 0
                        )
                        {

                            if(timeAtCValues[kk]-timeAtCValues[kk-1] > 0.0)
                            {
                                interpolatedCdot[kk-1] = (rhoAtCValues[kk]*interpolatedC[kk]-rhoAtCValues[kk-1]*interpolatedC[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                            }
                            else
                            {
                                interpolatedCdot[kk-1] = 0.0;
                            }
                        }
                        else
                        {
                            if(timeAtCValues[kk]-timeAtCValues[kk-1] > 0.0)
                            {
                                interpolatedCdot[kk-1] = (rhoAtCValues[kk]*interpolatedC[kk]-rhoAtCValues[kk-1]*interpolatedC[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                            }
                            else
                            {
                                interpolatedCdot[kk-1] = 0.0;
                            }
                        }
                    }
                    else
                    {
                        interpolatedCdot[kk-1] = 0;
                    }
                }
            }

            if(!homogeneous)
            {
                if
                (
                    zInterval[zi] > SMALL
                    &&
                    zInterval[zi] < 1.0 - SMALL
                )
                {
                    if(maxPV > SMALL)
                    {

                        interpolatedCdot[0] = rhoAtCValues[1]*interpolatedC[1]/timeAtCValues[1];
                    }
                    else
                    {
                        interpolatedCdot[interpolatedCdot.size()-2] = 0;
                        interpolatedCdot[interpolatedCdot.size()-1] = 0.0;
                        interpolatedCdot[0] = 0;
                    }
                }

            }

            if(inertMinMaxZ)
            {
                if(zi == 0 || zi == zInterval.size()-1)
                {
                    forAll(interpolatedCdot, i)
                    {
                       interpolatedCdot[i] = 0.0;
                    }
                }
            }

            if(!homogeneous)
            {
                interpolatedSh = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[outputData.size()-1][zi][z2i]);

                interpolatedVirtualY[virtualIndexing::O2] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::O2][zi][z2i]);
                interpolatedVirtualY[virtualIndexing::N2] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::N2][zi][z2i]);
                interpolatedVirtualY[virtualIndexing::CO2] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::CO2][zi][z2i]);
                interpolatedVirtualY[virtualIndexing::H2O] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::H2O][zi][z2i]);
                interpolatedVirtualY[virtualIndexing::fuel] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::fuel][zi][z2i]);
                interpolatedVirtualY[virtualIndexing::H2] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::H2][zi][z2i]);

                interpolatedVirtualY[virtualIndexing::CO] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::CO][zi][z2i]);

                forAll(interpolatedOutputY, i)
                {
                    interpolatedOutputY[i] = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], outputData[PSRtableTimeOrder::END_ + i][zi][z2i]);
                }

            }
            else
            {
                #include "makeHomogeneousTable.H"
            }

            label tableFieldSize = tableData[0].size();
            forAll(tableData, i)
            {
                tableData[i].setSize(tableFieldSize + interpolatedCdot.size());
            }

            scalar estimatedTauID = GREAT;
            bool gotTauID = false;
            bool gotFullCombustion = false;
            scalar estimatedTauCombEnd = GREAT;

            if(zInterval[zi] > SMALL && zInterval[zi] < 1.0 - SMALL)
            {
                if(writeOutputData)
                {
                    mkDir(args.path()/"PSRData");

                    OFstream interpolatedCOut
                    (
                        args.path()/"PSRData"/"PSRData.p"
                      + Foam::name(pInterval[ip]/1e5) + "bar.T"
                      + Foam::name(tInterval[it]) + "K.Chi"
                      + Foam::name(curChi) + ".Z"
                      + Foam::name(zInterval[zi]) + ".Z2"
                      + Foam::name(z2Interval[z2i]) +".dat"
                    );

                    for(label kk = 0; kk < interpolatedCdot.size() - 1; kk++)
                    {
                        interpolatedCOut << timeAtCValues[kk] << token::TAB << interpolatedC[kk] << token::TAB << interpolatedCdot[kk] << token::TAB << interpolatedT[kk] << endl;
                    }
                }
            }

            forAll(interpolatedCdot, i)
            {

                tableData[0][fieldIndexInTable] = interpolatedCdot[i];
                tableData[1][fieldIndexInTable] = maxPV;
                tableData[2][fieldIndexInTable] = minPV;

                {
                    tableData[3][fieldIndexInTable] = GREAT;
                }


                {
                    tableData[4][fieldIndexInTable] = 0.0;
                }

                tableData[5][fieldIndexInTable] = interpolatedSh[i];

                for(label k = 0; k < nVirtualSpecies; k++)
                {
                    tableData[k+6][fieldIndexInTable] = interpolatedVirtualY[k][i];
                }

                label outputTableIndex = 0;

                for(label k = 0; k < nOutputSpecies; k++)
                {
                    tableData[k+6+nVirtualSpecies][fieldIndexInTable] = interpolatedOutputY[outputTableIndex][i];
                    outputTableIndex++;
                }

                tableData[tableData.size()-1][fieldIndexInTable] = timeAtCValues[i];


                fieldIndexInTable++;

            }
            /*
            if(computeNOx)
            {

                scalar maxNOx = max(outputNOxData[NOxOrder::pvNOx][zi][z2i]);
                scalarField normalizedNOx = outputNOxData[NOxOrder::pvNOx][zi][z2i]/max(maxNOx, SMALL);

                // updating quantities as function of normalized progress variable c
                scalarField normalizedNOxAtCValues = interpolateXY(interpolatedC, outputData[PSRtableTimeOrder::c][zi][z2i], normalizedNOx);

                scalarField interpolatedNOxPVDot(interpolatedC.size(),0);

                for(label kk = 1; kk < interpolatedCdot.size(); kk++)
                {

                    if
                    (
                        maxPV > SMALL
                        &&
                        zInterval[zi] > SMALL
                        &&
                        zInterval[zi] < 1.0 - SMALL
                    )
                    {
                        if
                        (
                            mag(deltaTemperature) < 10
                            ||
                            deltaTemperature < 0
                        )
                        {

                            if(timeAtCValues[kk]-timeAtCValues[kk-1] > 0.0)
                            {
                                interpolatedNOxPVDot[kk-1] = (rhoAtCValues[kk]*normalizedNOxAtCValues[kk]-rhoAtCValues[kk-1]*normalizedNOxAtCValues[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                            }
                            else
                            {
                                interpolatedNOxPVDot[kk-1] = 0.0;
                            }

                        }
                        else
                        {
                            if(timeAtCValues[kk]-timeAtCValues[kk-1] > 0.0)
                            {
                                interpolatedNOxPVDot[kk-1] = (rhoAtCValues[kk]*normalizedNOxAtCValues[kk]-rhoAtCValues[kk-1]*normalizedNOxAtCValues[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                            }
                            else
                            {
                                interpolatedNOxPVDot[kk-1] = 0.0;
                            }

                        }
                    }
                    else
                    {
                        interpolatedNOxPVDot[kk-1] = 0;
                    }
                }

                // updating quantities as function of normalized nox progress variable

                scalarField interpolatedNOxdot(NOxValues.size(),0);

                scalarField timeAtNOxValues(NOxValues.size(), 0);

                timeAtNOxValues = interpolateXY(NOxValues, normalizedNOx,  outputNOxData[NOxOrder::noxTime][zi][z2i]);
                scalarField wNOxAtNOxValues = interpolateXY(NOxValues, normalizedNOx,  outputNOxData[NOxOrder::wNOx][zi][z2i]);
                for(label kk = 1; kk < interpolatedNOxdot.size(); kk++)
                {
                    if
                    (
                        maxPV > SMALL
                        &&
                        zInterval[zi] > SMALL
                        &&
                        zInterval[zi] < 1.0 - SMALL
                    )
                    {
                        if
                        (
                            mag(deltaTemperature) < 10
                            ||
                            deltaTemperature < 0
                        )
                        {

                            if
                            (
                                timeAtNOxValues[kk]-timeAtNOxValues[kk-1] > 0.0
                                &&
                                tInterval[it] >= TMinForChemistry
                            )
                            {
                                interpolatedNOxdot[kk-1] = (rhoAtCValues[kk]*NOxValues[kk]-rhoAtCValues[kk-1]*NOxValues[kk-1])/(timeAtNOxValues[kk]-timeAtNOxValues[kk-1]);
                            }
                            else
                            {
                                interpolatedNOxdot[kk-1] = 0.0;
                            }


                        }
                        else
                        {
                            if
                            (
                                timeAtNOxValues[kk]-timeAtNOxValues[kk-1] > 0.0
                                &&
                                tInterval[it] >= TMinForChemistry
                            )
                            {
                                interpolatedNOxdot[kk-1] = (rhoAtCValues[kk]*NOxValues[kk]-rhoAtCValues[kk-1]*NOxValues[kk-1])/(timeAtNOxValues[kk]-timeAtNOxValues[kk-1]);
                            }
                            else
                            {
                                interpolatedNOxdot[kk-1] = 0.0;
                            }

                        }
                    }
                    else
                    {
                        interpolatedNOxdot[kk-1] = 0;
                    }

                }
                if
                (
                    zInterval[zi] > SMALL
                    &&
                    zInterval[zi] < 1.0 - SMALL
                )
                {

                    if
                    (
                        maxPV > SMALL
                        &&
                        tInterval[it] >= TMinForChemistry
                    )
                    {
                        interpolatedNOxdot[0] = rhoAtCValues[1]*NOxValues[1]/timeAtCValues[1];
                    }
                    else
                    {
                        interpolatedNOxdot = 0;
                    }

                }
                if(inertMinMaxZ)
                {
                    if(zi == 0 || zi == zInterval.size()-1)
                    {
                        forAll(interpolatedNOxdot, i)
                        {
                            interpolatedNOxdot[i] = 0.0;
                        }
                    }
                }


                if(writeOutputData)
                {

                    OFstream interpolatedNOxOut
                    (
                        args.path()/"PSRData"/"NOxData.p"
                      + Foam::name(pInterval[ip]/1e5) + "bar.T"
                      + Foam::name(tInterval[it]) + "K.Chi"
                      + Foam::name(curChi) + ".Z"
                      + Foam::name(zInterval[zi]) + ".Z2"
                      + Foam::name(z2Interval[z2i]) +".dat"
                    );
                    OFstream interpolatedNOxPVOut
                    (
                        args.path()/"PSRData"/"NOxPVData.p"
                      + Foam::name(pInterval[ip]/1e5) + "bar.T"
                      + Foam::name(tInterval[it]) + "K.Chi"
                      + Foam::name(curChi) + ".Z"
                      + Foam::name(zInterval[zi]) + ".Z2"
                      + Foam::name(z2Interval[z2i]) +".dat"
                    );

                    {
                        forAll(NOxValues, kk)
                        {
                            interpolatedNOxOut << timeAtNOxValues[kk] << token::TAB << NOxValues[kk] << token::TAB << interpolatedNOxdot[kk] << endl;
                        }

                        forAll(NOxValues, kk)
                        {
                            interpolatedNOxPVOut << timeAtCValues[kk] << token::TAB << interpolatedC[kk] << token::TAB << normalizedNOxAtCValues[kk] << token::TAB << interpolatedNOxPVDot[kk] << endl;
                        }

                    }
                }

                label tableNOxFieldSize = tableNOxData[0].size();

                forAll(tableNOxData, i)
                {
                    tableNOxData[i].setSize(tableNOxFieldSize + NOxValues.size());
                }

                forAll(interpolatedNOxdot, i)
                {

                    tableNOxData[0][fieldIndexInTableNOx] = interpolatedNOxdot[i];
                    tableNOxData[1][fieldIndexInTableNOx] = interpolatedNOxPVDot[i];
                    tableNOxData[2][fieldIndexInTableNOx] = maxNOx;
                    fieldIndexInTableNOx++;

                }

            }*/

        }

    }

}
