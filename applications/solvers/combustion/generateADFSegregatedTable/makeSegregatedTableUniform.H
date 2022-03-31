Info << "start, making segregation data" << endl;

scalar tSize = tInterval.size();
scalar pSize = pInterval.size();
scalar zSize = zInterval.size();
scalar cSize = interpolatedC.size();

scalar minZ = min(zInterval);
scalar maxZ = max(zInterval);

scalar minP = min(pInterval);
scalar maxP = max(pInterval);

scalar minT = min(tInterval);
scalar maxT = max(tInterval);

scalar minC = min(interpolatedC);
scalar maxC = max(interpolatedC);

label curSegregatedLabel = 0;

forAll(pInterval, ip)
{

    scalar pVal = pInterval[ip];

    label pj, ipPrev;

    getClosestIndexes(pj, ipPrev, pVal, pInterval, minP, maxP);

    forAll(tInterval, it)
    {

        scalar TVal = tInterval[it];

        label tj, itPrev;
        getClosestIndexes(tj, itPrev, TVal, tInterval, minT, maxT);

        labelList pvZAddressing(cSize*zSize);

        label curLabel = 0;

        typedef List<Tuple2<scalar, List<Tuple2<scalar, scalar> > > > twoDTable;

        typedef Tuple2<scalar, List<Tuple2<scalar, scalar> > > cElement;

        typedef List<Tuple2<scalar, scalar> > zElement;

        typedef Tuple2<scalar, scalar>  zElementInTable;

        typedef interpolation2DTable<scalar> scalarInterpolation2DTable;

        PtrList<twoDTable> cz2DTable(tableData.size());

        forAll(cz2DTable, czi)
        {
            cz2DTable.set
            (
                czi,
                new twoDTable(0)
            );
        }

        forAll(interpolatedC, ic)
        {

            scalar cValue = interpolatedC[ic];

            PtrList<zElement> zDataInTable(tableData.size());

            forAll(zDataInTable, cdi)
            {
                zDataInTable.set
                (
                    cdi,
                    new zElement(0)
                );
            }

            forAll(zInterval, iz)
            {

                scalar zValue = zInterval[iz];

                label zj, izPrev;
                getClosestIndexes(zj, izPrev, zValue, zInterval, minZ, maxZ);

                label cj, icPrev;
                getClosestIndexes(cj, icPrev, cValue, interpolatedC, 0.0, 1.0);

                label indexInTable = getTableFullIndex(pj, tj, zj, cj, tSize, zSize, cSize);
                pvZAddressing[curLabel] = indexInTable;

                forAll(zDataInTable, cdi)
                {
                    zElementInTable curZElement(zInterval[iz], tableData[cdi][indexInTable]);
                    zDataInTable[cdi].append(curZElement);
                }

                curLabel++;
            }

            forAll(cz2DTable, czi)
            {
                cElement cz2DTableData(interpolatedC[ic], zDataInTable[czi]);
                cz2DTable[czi].append(cz2DTableData);
            }

        }

        PtrList<scalarInterpolation2DTable> interpolatedDataTable(tableData.size());

        forAll(interpolatedDataTable, idti)
        {
            interpolatedDataTable.set
            (
                idti,
                new scalarInterpolation2DTable
                (
                    cz2DTable[idti],
                    scalarInterpolation2DTable::CLAMP,
                    runTime.constant()/"tmpTable"+Foam::name(idti)
                )
            );

            interpolatedDataTable[idti].checkOrder();
        }


        label cInterpSize = interpolationCSize + 1;
        scalar deltaInterpC = (maxC - minC)/(scalar(interpolationCSize));

        scalarField cValues(cInterpSize, 0.0);

        forAll(cValues, cvi)
        {
            cValues[cvi] = scalar(cvi)*deltaInterpC;
        }

        label zInterpSize = interpolationZSize + 1;
        scalar deltaInterpZ = (maxZ - minZ)/(scalar(interpolationZSize));

        scalarField zValues(zInterpSize, 0.0);

        forAll(zValues, zvi)
        {
            zValues[zvi] = scalar(zvi)*deltaInterpZ;
        }

        forAll(zInterval, izi)
        {

            scalar curZ = zInterval[izi];
            scalar maxZ2 = (1.0 - curZ)*curZ;

            forAll(interpolatedC, ici)
            {

                scalar curC = interpolatedC[ici];

                scalar maxC2 = (1.0 - curC)*curC;

                register scalarField zValuesAboveTol(0);
                register scalarField cValuesAboveTol(0);

                scalar deltaZ = (1.0)/scalar(nUniformPoints);
                scalar deltaC = (1.0)/scalar(nUniformPoints);

                zValuesAboveTol.setSize(nUniformPoints + 1);
                cValuesAboveTol.setSize(nUniformPoints + 1);

                forAll(zValuesAboveTol, zzzi)
                {
                    zValuesAboveTol[zzzi] = scalar(zzzi) * deltaZ;
                }
                forAll(cValuesAboveTol, ccci)
                {
                    cValuesAboveTol[ccci] = scalar(ccci) * deltaC;
                }
                scalarField zValuesZC(zValuesAboveTol);
                scalarField cValuesZC(cValuesAboveTol);

                forAll(c2Interval, ic2i)
                {

                    scalar curC2 = c2Interval[ic2i]*maxC2;

                    bool isC2Max = false;

                    if(mag(curC2 - maxC2)  < 1e-6)
                    {
                        isC2Max = true;
                    }

#                   include "computeAlphaBetaC.H"

                    forAll(z2Interval, iz2i)
                    {

                        scalar curZ2 = z2Interval[iz2i]*maxZ2;

                        //Info << "ip = " << ip << ", it = " << it << ", izi = " << izi << ", ici = " << ici << ", ic2i = " << ic2i << ", iz2i = " << iz2i << endl;

                        Info << "Integrating the PDF for conditions: "
                                << "p = " << pInterval[ip]/1e5 << " bar; "
                                << "T = " << tInterval[it] << " K; "
                                << "Z = " << zInterval[izi] << "; "
                                << "Z2 = " << curZ2 << "; "
                                << "seg Z2 = " << z2Interval[iz2i] << "; "
                                << "c = " << interpolatedC[ici] << "; "
                                << "c2 = " << curC2 << "; "
                                << "seg c2 = " << c2Interval[ic2i] << endl;

                        bool isZ2Max = false;

                        if(mag(curZ2 - maxZ2)  < 1e-6)
                        {
                            isZ2Max = true;
                        }

#                       include "computeAlphaBetaZ.H"

                        PtrList<scalarField> interpolated2DTableValues(tableData.size());

                        forAll(interpolated2DTableValues, iti)
                        {
                            interpolated2DTableValues.set
                            (
                                iti,
                                new scalarField(zValuesZC.size()*cValuesZC.size(), 0.0)
                            );
                        }

                        PtrList<labelList> tableValuesAddressing(zValuesZC.size());
                        forAll(tableValuesAddressing, tvi)
                        {
                            tableValuesAddressing.set
                            (
                                tvi,
                                new labelList(cValuesZC.size(), -1)
                            );
                        }
                        if
                        (
                            curC2 > SMALL
                            &&
                            curZ2 > SMALL
                        )
                        {
                            label curLabelInInterpTable = 0;

                            forAll(zValuesZC, zvi)
                            {
                                forAll(cValuesZC, cvi)
                                {
                                    forAll(interpolated2DTableValues, ivi)
                                    {
                                        interpolated2DTableValues[ivi][curLabelInInterpTable]
                                        =
                                        interpolatedDataTable[ivi]
                                        (
                                            cValuesZC[cvi],
                                            zValuesZC[zvi]
                                        );
                                        tableValuesAddressing[zvi][cvi] = curLabelInInterpTable;
                                    }
                                    curLabelInInterpTable++;
                                }
                            }
                        }


                        label zj, izPrev;
                        getClosestIndexes(zj, izPrev, curZ, zInterval, minZ, maxZ);

                        label cj, icPrev;
                        getClosestIndexes(cj, icPrev, curC, interpolatedC, 0.0, 1.0);

                        label indexInTable = getTableFullIndex(pj, tj, zj, cj, tSize, zSize, cSize);

                        scalar curCMin =  tableData[1][indexInTable];
                        scalar curCMax =  tableData[2][indexInTable];

                        scalar curCAbs = curCMin + curC * (curCMax - curCMin);

                        if(alphaZ > 300.0 || betaZ > 300.0)
                        {
                            //scalar fMax = 1.0 / (1.0 + (betaZ - 1.0)/(alphaZ - 1.0));
                            //alphaZ = 500;
                            //betaZ = ((alphaZ - 1.0) - fMax * (alphaZ - 2.0))/fMax;
                            curZ2 = 0.0;
                        }
                        if(alphaC > 300.0 || betaC > 300.0)
                        {
                            //scalar fMax = 1.0 / (1.0 + (betaC - 1.0)/(alphaC - 1.0));
                            //alphaC = 500;
                            //betaC = ((alphaC - 1.0) - fMax * (alphaC - 2.0))/fMax;
                            curC2 = 0.0;
                        }

                        if
                        (
                            (curZ2 < SMALL)
                            &&
                            (curC2 < SMALL)
                        )
                        {


                            forAll(segregatedTableData, si)
                            {

                                segregatedTableData[si][curSegregatedLabel] = tableData[si][indexInTable];

                                if(si == segregatedTableData.size() - 1)
                                {
                                    Info << "writing data for p = " << pInterval[ip]/1e5 << " bar; "
                                        << "T = " << tInterval[it] << " K; "
                                        << "Z = " << zInterval[izi] << "; "
                                        << "Z2 = " << curZ2 << "; "
                                        << "c = " << interpolatedC[ici] << "; "
                                        << "c2 = " << curC2 << ", data = " << segregatedTableData[si][curSegregatedLabel]
                                        << ", iit = " << indexInTable << endl;
                                    Info << "zj = " << zj << ", izPrev = " << izPrev << ", cj = " << cj << ", icPrev = " << icPrev << endl;
                                    Info << "Tj = " << tj << ", itPrev = " << itPrev << ", pj = " << pj << ", ipPrev = " << ipPrev << endl;

                                }
                            }
                            segregatedCOmegaDot[curSegregatedLabel] = curC * tableData[cDotIndex][indexInTable];

                        }
                        else if(curZ2 < SMALL)
                        {

                            // variance of Z is zero, consider only variance for c

                            scalar cTest = 0;

                            // integrate pdf only for c
                            PtrList<scalarField> zConstantCData(tableData.size());

                            forAll(zConstantCData, ccci)
                            {

                                zConstantCData.set
                                (
                                    ccci,
                                    new scalarField(cValuesAboveTol, 0)
                                );

                                forAll(zConstantCData[ccci], jcc)
                                {
                                    zConstantCData[ccci][jcc] = interpolatedDataTable[ccci](cValuesAboveTol[jcc], curZ);
                                }

                            }

                            scalarField sumPDFData(tableData.size(), 0.0);
                            scalar sumPDF = 0;
                            scalar sumPDFCOmegaDot = 0;

                            for(label cvi = 0; cvi < cValuesAboveTol.size() - 1; cvi++)
                            {
                                scalar curPDFMinus = pdf(alphaC, betaC, cValuesAboveTol[cvi]);
                                scalar curPDFPlus = pdf(alphaC, betaC, cValuesAboveTol[cvi+1]);
                                scalar cMinus = cValuesAboveTol[cvi];
                                scalar cPlus = cValuesAboveTol[cvi+1];

                                if(isC2Max)
                                {
                                    curPDFPlus = 0.0;
                                    curPDFMinus = 0.0;

                                    if
                                    (
                                        mag(cValuesAboveTol[cvi]) < 1e-6
                                    )
                                    {
                                        curPDFMinus = 1.0-curC;
                                    }

                                    if
                                    (
                                        mag(cValuesAboveTol[cvi+1]) > (1.0 - 1.e-6)
                                    )
                                    {
                                        curPDFPlus = curC;
                                    }

                                }

                                sumPDF += 0.5*(curPDFPlus+curPDFMinus)*(cPlus-cMinus);

                                forAll(sumPDFData, spdi)
                                {
                                    sumPDFData[spdi] += 0.5*(zConstantCData[spdi][cvi+1]*curPDFPlus + zConstantCData[spdi][cvi]*curPDFMinus) * (cPlus-cMinus);
                                }

                                sumPDFCOmegaDot += 0.5*(cPlus*zConstantCData[cDotIndex][cvi+1]*curPDFPlus + cMinus*zConstantCData[cDotIndex][cvi]*curPDFMinus) * (cPlus-cMinus);

                                cTest += 0.5 * (cMinus*curPDFMinus + cPlus*curPDFPlus) * (cPlus-cMinus);

                            }

                            cTest /= (sumPDF+VSMALL);

                            // do the integration only for a limited number of points?
                            // using local vectors?

                            forAll(segregatedTableData, si)
                            {
                                segregatedTableData[si][curSegregatedLabel] = sumPDFData[si]/(sumPDF+VSMALL);
                            }

                            segregatedCOmegaDot[curSegregatedLabel] = sumPDFCOmegaDot/(sumPDF+VSMALL);

                            scalar cTestAbs = cTest * (curCMax - curCMin) + curCMin;
                            scalar cErr = mag(cTestAbs-curCAbs)/(curCAbs+VSMALL);

                            if(cErr > 1e-2)
                            {
                                Info << "no variance for Z, cTest = " << cTest
                                << ", cTestAbs = " << cTestAbs
                                << ", curCAbs = " << curCAbs
                                << ", curC = " << curC <<  ", err = " << cErr*100 << " %"
                                        << ", alphaC = " << alphaC
                                        << ", betaC = " << betaC << ", c2Interval = " << c2Interval[ic2i] << endl;
                            }

                        }
                        else if(curC2 < SMALL)
                        {

                            scalar zTest = 0;

                            // integrate pdf only for Z
                            register PtrList<scalarField> cConstantZData(tableData.size());

                            forAll(cConstantZData, zcci)
                            {
                                cConstantZData.set
                                (
                                    zcci,
                                    new scalarField(zValuesAboveTol.size(), 0)
                                );

                                forAll(cConstantZData[zcci], jzz)
                                {
                                    cConstantZData[zcci][jzz] = interpolatedDataTable[zcci](curC, zValuesAboveTol[jzz]);
                                }
                            }
                            // integrate PDF
                            register scalarField sumPDFData(tableData.size(), 0.0);
                            register scalar sumPDF = 0;

                            for(register label zvi = 0; zvi < zValuesAboveTol.size() - 1; zvi++)
                            {

                                scalar beta2 = boost::math::ibeta(max(SMALL,alphaZ), max(SMALL,betaZ), zValuesAboveTol[zvi + 1]);
                                scalar beta1 = boost::math::ibeta(max(SMALL,alphaZ), max(SMALL,betaZ), zValuesAboveTol[zvi]);
                                scalar betaDiff = beta2 - beta1;

                                forAll(sumPDFData, spdi)
                                {
                                    sumPDFData[spdi] += betaDiff*cConstantZData[spdi][zvi];
                                }
                                zTest += betaDiff*zValuesAboveTol[zvi];
                            }

                            scalar invSumPDF = 1.0/(sumPDF+VSMALL);

                            scalar zErr = mag(zTest-curZ)/(curZ+VSMALL);

                            forAll(segregatedTableData, si)
                            {
                                segregatedTableData[si][curSegregatedLabel] = sumPDFData[si];
                            }

                            segregatedCOmegaDot[curSegregatedLabel] = curC * tableData[cDotIndex][indexInTable];

                            if(zErr > 1e-2)
                            {
                                Info << "no variance for C, zTest = " << zTest << ", curZ = " << curZ
                                        << ", err = " << zErr*100 << " %" << ", alphaZ = " << alphaZ
                                        << ", betaZ = " << betaZ << ", z2Interval = " << z2Interval[iz2i] << endl;
                            }

                        }
                        else
                        {


                        }

                        curSegregatedLabel++;

                        Info << "Segregated table generation is at " << scalar(curSegregatedLabel-1)/scalar(segregatedTableSize)*100 << "%" << endl;

                    }
                }
            }
        }
    }
}


Info << "END, making segregation data" << endl;
