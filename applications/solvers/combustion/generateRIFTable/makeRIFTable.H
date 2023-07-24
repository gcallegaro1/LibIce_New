{
    curFileIndex = 0;

    forAll(zInterval, zi)
    {

        forAll(z2Interval, z2i)
        {

           // Info << "Updating table for Z = " << zInterval[zi] << ", z2Interval = " << z2Interval[z2i] << endl;

            PtrList<scalarField> interpolatedVectors(7+nVirtualSpecies+nOutputSpecies);
            forAll(interpolatedVectors, ivi)
            {
                interpolatedVectors.set
                (
                    ivi,
//                    new scalarField(timeIndex  - 1) // check this size
                    new scalarField(outputData[0][0][0].size()) // check this size
                );

                forAll(interpolatedVectors[ivi], kk)
                {
                    interpolatedVectors[ivi][kk] = outputData[ivi][zi][z2i][kk];
                }

            }
 
 
            scalarField CAbs = interpolatedVectors[PSRtableTimeOrder::c];
            
            forAll(interpolatedVectors[PSRtableTimeOrder::c], kk)
            {
//                if(maxC0[zi][z2i] > 5e-2)
//                if(maxC0[zi][z2i] > 1e-3)
//                if(mag(maxC0[zi][z2i]) > 1e-5)
//                if(mag(maxC0[zi][z2i]) > 1e-10)
                {
                    interpolatedVectors[PSRtableTimeOrder::c][kk] /= (mag(maxC0[zi][z2i] - c0[zi][z2i]) + SMALL);
                }
//                else
//                {
//                    interpolatedVectors[PSRtableTimeOrder::c][kk] = 0.0;
//                }
            }

            Info << "to interpolate: c" << endl;
           // Info << interpolatedVectors[PSRtableTimeOrder::c] << endl;
            Info << "to interpolate: time" << endl;
          //  Info << interpolatedVectors[PSRtableTimeOrder::time] << endl;


            scalarField interpolatedCdot(interpolatedC.size(),0);

            PtrList<scalarField> interpolatedVirtualY(nVirtualSpecies);

            forAll(interpolatedVirtualY, i)
            {

//                Info << "virtual Y = " << i << endl;

                interpolatedVirtualY.set
                (
                    i,
                    new scalarField(interpolatedC.size(),0)
                );

//                Info << "interpolatedVirtualY = " << i  << ", size = " << interpolatedVirtualY[i].size() << endl;

            }

            PtrList<scalarField> interpolatedOutputY(Youtput.size());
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

            scalarField interpolatedT(interpolatedC.size(), 0);
            scalarField interpolatedCAbs(interpolatedC.size(), 0);
            scalarField interpolatedCdotAbs(interpolatedC.size(), 0);

            timeAtCValues = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::time]);
            
            interpolatedCAbs = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], CAbs);
            
            for(label kk = 1; kk < interpolatedCdot.size(); kk++)
            {
                if(timeAtCValues[kk]-timeAtCValues[kk-1] > 0.0)
                {
                    interpolatedCdot[kk-1] = (interpolatedC[kk]-interpolatedC[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                    
                    interpolatedCdotAbs[kk-1] = (interpolatedCAbs[kk]-interpolatedCAbs[kk-1])/(timeAtCValues[kk]-timeAtCValues[kk-1]);
                }
                else
                {
                    interpolatedCdot[kk-1] = 0.0;
                    interpolatedCdotAbs[kk-1] = 0.0;
                }
            }

            Info << "Interpolated: c" << endl;
         //   Info << interpolatedC << endl;
            Info << "Interpolated: time" << endl;
           // Info << timeAtCValues << endl;


            interpolatedVirtualY[virtualIndexing::O2] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::O2]);
            interpolatedVirtualY[virtualIndexing::N2] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::N2]);
            interpolatedVirtualY[virtualIndexing::CO2] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::CO2]);
            interpolatedVirtualY[virtualIndexing::H2O] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::H2O]);
            interpolatedVirtualY[virtualIndexing::fuel] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::fuel]);
            interpolatedVirtualY[virtualIndexing::H2] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::H2]);
            interpolatedVirtualY[virtualIndexing::CO] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::CO]);

/*
            Info << "sizes = " << endl;
                  Info  << "timeAtCValues = "  << timeAtCValues.size() << endl;
                  Info  << ", interpolatedC = " << interpolatedC.size() << endl;
                  Info  << ", interpolatedVirtualY = " << interpolatedVirtualY.size() << endl;
                  Info  << ", fuel = " << interpolatedVirtualY[virtualIndexing::fuel].size() << endl;
                  Info  << ", O2 = " << interpolatedVirtualY[virtualIndexing::O2].size()<< endl;
                  Info  << ", H2O = " << interpolatedVirtualY[virtualIndexing::H2O].size()<< endl;
                  Info  << ", CO2 = " << interpolatedVirtualY[virtualIndexing::CO2].size() << endl;
                  Info  << ", N2 = " << interpolatedVirtualY[virtualIndexing::N2].size() << endl;
                  Info  << ", CO = " << interpolatedVirtualY[virtualIndexing::CO].size() << endl;
                  Info  << ", H2 = " << interpolatedVirtualY[virtualIndexing::H2].size() << endl;
*/

            forAll(interpolatedVirtualY[0], kk)
            {

/*
                Info << timeAtCValues[kk] << token::TAB
                            << interpolatedC[kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::fuel][kk]<< token::TAB
                            << interpolatedVirtualY[virtualIndexing::CO2][kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::H2O][kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::O2][kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::N2][kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::CO][kk] << token::TAB
                            << interpolatedVirtualY[virtualIndexing::H2][kk] << endl;
*/
                
                if(writeOutputData)
                {
                    rifTableFiles[curFileIndex]
                                << timeAtCValues[kk] << token::TAB                                      //1
                                << interpolatedC[kk] << token::TAB                                      //2
                                << interpolatedVirtualY[virtualIndexing::fuel][kk]<< token::TAB         //3
                                << interpolatedVirtualY[virtualIndexing::CO2][kk] << token::TAB         //4
                                << interpolatedVirtualY[virtualIndexing::H2O][kk] << token::TAB         //5
                                << interpolatedVirtualY[virtualIndexing::O2][kk] << token::TAB          //6
                                << interpolatedVirtualY[virtualIndexing::N2][kk] << token::TAB          //7
                                << interpolatedVirtualY[virtualIndexing::CO][kk] << token::TAB          //8
                                << interpolatedVirtualY[virtualIndexing::H2][kk]  << token::TAB         //9
                                << equilibriumC[zi][z2i] << token::TAB                                  //10
                                << interpolatedC[kk] * maxC0[zi][z2i] << token::TAB                     //11
                                << maxC0[zi][z2i] << endl;                                              //12
                }
            }

            Info << "rifTableFiles files done" << endl;

            curFileIndex++;

            forAll(interpolatedOutputY, i)
            {
                interpolatedOutputY[i] = interpolateXY(interpolatedC, interpolatedVectors[PSRtableTimeOrder::c], interpolatedVectors[PSRtableTimeOrder::END_ + i]);
            }


            Info << "interpolatedOutputY done" << endl;

            label tableFieldSize = tableData[0].size();
            forAll(tableData, i)
            {
                tableData[i].setSize(tableFieldSize + interpolatedCdot.size());
            }

            Info << "tableData done" << endl;

            forAll(interpolatedCdot, i)
            {

                //tableData[0][fieldIndexInTable] = interpolatedCdotAbs[i];//interpolatedCdot[i];
                tableData[0][fieldIndexInTable] = interpolatedCdot[i];
                tableData[1][fieldIndexInTable] = maxC0[zi][z2i];
                tableData[2][fieldIndexInTable] = c0[zi][z2i];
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

            Info << "tableData interpolated end" << endl;


        }
    }
}
