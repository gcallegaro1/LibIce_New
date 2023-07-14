Info << "start, making segregation data" << endl;

scalar tSize = tInterval.size();
scalar pSize = pInterval.size();
scalar chiSize = ChiInterval.size();
scalar zSize = zInterval.size();
scalar cSize = interpolatedC.size();
scalar z2ADFSize = z2ValuesADF.size();



scalar minZ = min(zInterval);
scalar maxZ = max(zInterval);

scalar minZ2 = min(z2ValuesADF);
scalar maxZ2 = max(z2ValuesADF);

scalar minP = min(pInterval);
scalar maxP = max(pInterval);

scalar minT = min(tInterval);
scalar maxT = max(tInterval);

scalar minChi = min(ChiInterval);
scalar maxChi = max(ChiInterval);

scalar minC = min(interpolatedC);
scalar maxC = max(interpolatedC);

label curSegregatedLabel = 0;

scalar meanError = 0;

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

        forAll(ChiInterval, ichi)
        {

            scalar ChiVal = ChiInterval[ichi];

            label chij, ichiPrev;
            getClosestIndexes(chij, ichiPrev, ChiVal, ChiInterval, minChi, maxChi);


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

                    label z2j, z2Prev;
                    getClosestIndexes(z2j, z2Prev, 0.0, z2ValuesADF, minZ2, maxZ2);

                    label indexInTable = getADFTableFullIndex
                    (
                        pj,
                        tj,
                        chij,
                        zj,
                        z2j,
                        cj,
                        tSize,
                        chiSize,
                        zSize,
                        z2ADFSize,
                        cSize
                    );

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
                                    << "Chi = " << ChiInterval[ichi] << " 1/s; "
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

                            register scalarField localCValues(interpolationCSize);
                            register scalarField localZValues(interpolationZSize);

                            register scalarField zValuesAboveTol(0);
                            register scalarField cValuesAboveTol(0);

                            register scalarField pdfValuesZ(0);
                            register scalarField pdfValuesC(0);



                            if
                            (
                                curC2 > SMALL
                                &&
                                curZ2 > SMALL
                            )
                            {

                                #include "setLocalVectorsZC.H"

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

                            label z2j, z2Prev;
                            getClosestIndexes(z2j, z2Prev, 0.0, z2ValuesADF, minZ2, maxZ2);

                            label indexInTable = getADFTableFullIndex
                            (
                                pj,
                                tj,
                                chij,
                                zj,
                                z2j,
                                cj,
                                tSize,
                                chiSize,
                                zSize,
                                z2ADFSize,
                                cSize
                            );

                            scalar curCMin =  tableData[1][indexInTable];
                            scalar curCMax =  tableData[2][indexInTable];

                            scalar curCAbs = curCMin + curC * (curCMax - curCMin);

                            if(alphaZ > 500.0 || betaZ > 500.0)
                            {
                                //scalar fMax = 1.0 / (1.0 + (betaZ - 1.0)/(alphaZ - 1.0));
                                //alphaZ = 500;
                                //betaZ = ((alphaZ - 1.0) - fMax * (alphaZ - 2.0))/fMax;
                                curZ2 = 0.0;
                            }
                            if(alphaC > 500.0 || betaC > 500.0)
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


                                //Info << "case 2" << endl;

                                forAll(segregatedTableData, si)
                                {

                                    //Info << "si = " << si << ", segregatedcDotIndex = " << segregatedcDotIndex << endl;
                                    //Info << "cMinIndex = " << cMinIndex << ", cMaxIndex = " << cMaxIndex << ", indexInTable = " << indexInTable << endl;

                                    if(si == segregatedcDotIndex)
                                    {
                                        scalar cMin0 = tableData[cMinIndex][indexInTable];
                                        scalar cMax0 = tableData[cMaxIndex][indexInTable];
                                        segregatedTableData[si][curSegregatedLabel] = (cMax0 - cMin0) * tableData[si][indexInTable];
                                    }
                                    else
                                    {
                                        segregatedTableData[si][curSegregatedLabel] = tableData[si][indexInTable];
                                    }

    /*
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
    */
                                }
                                segregatedCOmegaDot[curSegregatedLabel] = curC * tableData[cDotIndex][indexInTable];

                            }
                            else if(curZ2 < SMALL)
                            {

                                #include "setLocalVectorsC2.H"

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
                                        if(spdi != segregatedcDotIndex)
                                        {
                                            sumPDFData[spdi] += 0.5*(zConstantCData[spdi][cvi+1]*curPDFPlus + zConstantCData[spdi][cvi]*curPDFMinus) * (cPlus-cMinus);
                                        }
                                        else
                                        {
                                            scalar cMinPlus = zConstantCData[cMinIndex][cvi+1];
                                            scalar cMaxPlus = zConstantCData[cMaxIndex][cvi+1];

                                            scalar cMinMinus = zConstantCData[cMinIndex][cvi];
                                            scalar cMaxMinus = zConstantCData[cMaxIndex][cvi];

                                            scalar deltaCMinus = cMaxMinus-cMinMinus;
                                            scalar deltaCPlus = cMaxPlus-cMinPlus;

                                            if(spdi == segregatedcDotIndex)
                                            {
                                                scalar cMinPlus = zConstantCData[cMinIndex][cvi+1];
                                                scalar cMaxPlus = zConstantCData[cMaxIndex][cvi+1];

                                                scalar cMinMinus = zConstantCData[cMinIndex][cvi];
                                                scalar cMaxMinus = zConstantCData[cMaxIndex][cvi];

                                                scalar deltaCMinus = cMaxMinus-cMinMinus;
                                                scalar deltaCPlus = cMaxPlus-cMinPlus;

                                                sumPDFData[spdi] += 0.5*(zConstantCData[spdi][cvi+1]*curPDFPlus*deltaCPlus + zConstantCData[spdi][cvi]*curPDFMinus*deltaCMinus) * (cPlus-cMinus);

                                            }
                                            else
                                            {
                                                sumPDFData[spdi] += 0.5*(zConstantCData[spdi][cvi+1]*curPDFPlus*deltaCPlus + zConstantCData[spdi][cvi]*curPDFMinus*deltaCMinus) * (cPlus-cMinus);
                                            }
                                        }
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

                                #include "setLocalVectorsZ2.H"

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

                                /*
                                Info << "PDF for Zi = " << zInterval[izi] << " Z2i = " << z2Interval[iz2i] << ", c = " << interpolatedC[ici] << endl;
                                for(register label zvi = 0; zvi < zValuesAboveTol.size(); zvi++)
                                {
                                    Info << "Zi = " << zValuesAboveTol[zvi] << " pdf = " <<  pdfValuesZ[zvi]
                                    << ", cDot = " << cConstantZData[segregatedcDotIndex ][zvi]<< endl;
                                }
                                */


                                for(register label zvi = 0; zvi < zValuesAboveTol.size() - 1; zvi++)
                                {
                                    /*
                                    register scalar curPDFMinus = pdf(alphaZ, betaZ, zValuesAboveTol[zvi]);
                                    register scalar curPDFPlus = pdf(alphaZ, betaZ, zValuesAboveTol[zvi+1]);

                                    register scalar pdfM = pdfValuesZ[zvi];
                                    register scalar pdfP = pdfValuesZ[zvi+1];

                                    Info << "curPDFMinus = " << curPDFMinus << ", pdfM = " << pdfM << endl;
                                    Info << "curPDFPlus = " << curPDFPlus << ", pdfP = " << pdfP << endl;
                                    */

                                    scalar curPDFMinus = pdfValuesZ[zvi];
                                    scalar curPDFPlus = pdfValuesZ[zvi+1];

                                    scalar zMinus = zValuesAboveTol[zvi];
                                    scalar zPlus = zValuesAboveTol[zvi+1];

                                    if(isZ2Max)
                                    {
                                        curPDFPlus = 0.0;
                                        curPDFMinus = 0.0;

                                        if
                                        (
                                            mag(zValuesAboveTol[zvi]) < 1e-6
                                        )
                                        {
                                            curPDFMinus = 1.0-curZ;
                                        }

                                        if
                                        (
                                            mag(zValuesAboveTol[zvi+1]) > (1.0 - 1.e-6)
                                        )
                                        {
                                            curPDFPlus = curZ;
                                        }

                                    }

                                    scalar dz = zPlus-zMinus;

                                    //sumPDF += 0.5*(curPDFPlus+curPDFMinus)*(zPlus-zMinus);
                                    sumPDF += 0.5*(curPDFPlus+curPDFMinus)*dz;

                                    forAll(sumPDFData, spdi)
                                    {
                                        if(spdi == segregatedcDotIndex)
                                        {
                                            scalar cMinPlus = cConstantZData[cMinIndex][zvi+1];
                                            scalar cMaxPlus = cConstantZData[cMaxIndex][zvi+1];

                                            scalar cMinMinus = cConstantZData[cMinIndex][zvi];
                                            scalar cMaxMinus = cConstantZData[cMaxIndex][zvi];

                                            scalar deltaCMinus = cMaxMinus-cMinMinus;
                                            scalar deltaCPlus = cMaxPlus-cMinPlus;

                                            if(zMinus > zMaxForRR)
                                            {
                                                deltaCMinus = 0.0;
                                                deltaCPlus = 0.0;
                                            }

                                            sumPDFData[spdi]
                                                            +=
                                                                0.5
                                                                *
                                                                (
                                                                    cConstantZData[spdi][zvi+1]*curPDFPlus*deltaCPlus
                                                                    +
                                                                    cConstantZData[spdi][zvi]*curPDFMinus*deltaCMinus
                                                                )
                                                                *
                                                                dz;
                                            
                                            
                                            /*
                                            sumPDFData[spdi]
                                                            +=
                                                                0.5
                                                                *
                                                                (
                                                                    cConstantZData[spdi][zvi+1]*curPDFPlus
                                                                    +
                                                                    cConstantZData[spdi][zvi]*curPDFMinus
                                                                )
                                                                *
                                                                dz;
                                            */
                                        }
                                        else
                                        {

                                            sumPDFData[spdi]
                                                             +=
                                                                0.5
                                                                *
                                                                (
                                                                    cConstantZData[spdi][zvi+1]*curPDFPlus
                                                                    +
                                                                    cConstantZData[spdi][zvi]*curPDFMinus
                                                                )
                                                                *
                                                                dz;

                                        }
                                    }

                                    zTest += 0.5 * (zMinus*curPDFMinus + zPlus*curPDFPlus) * dz;

                                }

                                zTest /= (sumPDF+VSMALL);

                                scalar invSumPDF = 1.0/(sumPDF+VSMALL);

                                scalar zErr = mag(zTest-curZ)/(curZ+VSMALL);

                                forAll(segregatedTableData, si)
                                {
                                    segregatedTableData[si][curSegregatedLabel] = sumPDFData[si]*invSumPDF;
                                    //segregatedTableData[si][curSegregatedLabel] = sumPDFData[si]/(sumPDF+VSMALL);

                                    /*
                                    if(tableData[si].name() == "cMin")
                                    {
                                        Info << "curZ = " << curZ << ", curZ2 = " << curZ2 << ", zErr = " << zErr << ", cMin = " << segregatedTableData[si][curSegregatedLabel]
                                                << ", alphaZ = " << alphaZ << ", betaZ = " << betaZ << ", seg = " << z2Interval[iz2i] << endl;
                                    }
                                    */

                                    /*
                                    if(si == segregatedcDotIndex)
                                    {
                                        scalar cMin0 = tableData[cMinIndex][indexInTable];
                                        scalar cMax0 = tableData[cMaxIndex][indexInTable];
                                        //scalar cDotADF = (cMax0 - cMin0) * tableData[si][indexInTable];
                                        scalar cDotADF = tableData[si][indexInTable];
                                        scalar cDotSeg = segregatedTableData[si][curSegregatedLabel];
                                        //Info << "cDot = " << cDotSeg << ", ADF cdot = " << cDotADF << endl;
                                        if(cDotSeg > cDotADF)
                                        {
                                            Info    << "cDotSeg > cDotADF: "
                                                    << "cDot = " << cDotSeg << ", ADF cdot = " << cDotADF
                                                    << ", Z = " << zInterval[izi]
                                                    << ", Z2 = " << z2Interval[iz2i]
                                                    << ", c = " << interpolatedC[ici]
                                                    << ", sumPDF = " << sumPDFData[si] << ", inv = " << invSumPDF
                                                    << endl;
                                        }
                                    }
                                    */
                                }

                                segregatedCOmegaDot[curSegregatedLabel] = curC * tableData[cDotIndex][indexInTable];

                                meanError += abs(zErr);

                                if(zErr > 1e-4)
                                {
                                    Info << "zTest = " << zTest << ", curZ = " << curZ
                                            << ", err = " << zErr*100 << " %" << ", alphaZ = " << alphaZ
                                            << ", betaZ = " << betaZ << ", z2Interval = " << z2Interval[iz2i] << endl;
                                }

                            }
                            else
                            {

    /**/
                                #include "setLocalVectors.H"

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
    /**/


                                // segregation for both c and z considered 8-)

                                scalar zTest = 0;

                                scalarField sumPDFData(tableData.size(), 0.0);
                                scalar sumPDF = 0;
                                scalar sumPDFZ = 0;
                                scalar sumPDFCOmegaDot = 0;

                                label totTableLabel = 0;

                                for(label zvi = 0; zvi < zValuesZC.size() - 1; zvi++)
                                {

                                    scalar curZPDFMinus = zpdfValuesZC[zvi]; //pdf(alphaZ, betaZ, zValuesAboveTol[zvi]);
                                    scalar curZPDFPlus = zpdfValuesZC[zvi+1]; //pdf(alphaZ, betaZ, zValuesAboveTol[zvi+1]);
                                    scalar zMinus = zValuesZC[zvi];
                                    scalar zPlus = zValuesZC[zvi+1];

                                    if(isZ2Max)
                                    {
                                        curZPDFPlus = 0.0;
                                        curZPDFMinus = 0.0;

                                        if
                                        (
                                            mag(zValuesAboveTol[zvi]) < 1e-6
                                        )
                                        {
                                            curZPDFMinus = 1.0-curZ;
                                        }

                                        if
                                        (
                                            mag(zValuesAboveTol[zvi+1]) > (1.0 - 1.e-6)
                                        )
                                        {
                                            curZPDFPlus = curZ;
                                        }

                                    }

                                    for(label cvi = 0; cvi < cValuesZC.size() - 1; cvi++)
                                    {

                                        scalar curCPDFMinus = cpdfValuesZC[cvi]; //pdf(alphaC, betaC, cValuesAboveTol[cvi]);
                                        scalar curCPDFPlus = cpdfValuesZC[cvi+1]; //pdf(alphaC, betaC, cValuesAboveTol[cvi+1]);
                                        scalar cMinus = cValuesZC[cvi];
                                        scalar cPlus = cValuesZC[cvi+1];

                                        if(isC2Max)
                                        {
                                            curCPDFPlus = 0.0;
                                            curCPDFMinus = 0.0;

                                            if
                                            (
                                                mag(cValuesAboveTol[cvi]) < 1e-6
                                            )
                                            {
                                                curCPDFMinus = 1.0-curC;
                                            }

                                            if
                                            (
                                                mag(cValuesAboveTol[cvi+1]) > (1.0 - 1.e-6)
                                            )
                                            {
                                                curCPDFPlus = curC;
                                            }

                                        }

                                        scalarField pdfValues(4,0);

                                        pdfValues[0] = curZPDFMinus*curCPDFMinus;
                                        pdfValues[1] = curZPDFPlus*curCPDFMinus;
                                        pdfValues[2] = curZPDFPlus*curCPDFPlus;
                                        pdfValues[3] = curZPDFMinus*curCPDFPlus;

                                        scalar areaTr = 0.5 * (zPlus - zMinus) * (cPlus - cMinus);

                                        forAll(sumPDFData, spdi)
                                        {
                                            scalarField interpolatedValues(4);

                                            label lb0 = tableValuesAddressing[zvi][cvi];
                                            label lb1 = tableValuesAddressing[zvi+1][cvi];
                                            label lb2 = tableValuesAddressing[zvi+1][cvi+1];
                                            label lb3 = tableValuesAddressing[zvi][cvi+1];

                                            interpolatedValues[0] = interpolated2DTableValues[spdi][lb0];
                                            interpolatedValues[1] = interpolated2DTableValues[spdi][lb1];
                                            interpolatedValues[2] = interpolated2DTableValues[spdi][lb2];
                                            interpolatedValues[3] = interpolated2DTableValues[spdi][lb3];

                                            scalar meanHeight0 =
                                            1.0 / 3.0
                                            *
                                            (
                                                interpolatedValues[0] * pdfValues[0]
                                                +
                                                interpolatedValues[1] * pdfValues[1]
                                                +
                                                interpolatedValues[2] * pdfValues[2]
                                            );

                                            scalar meanHeight1 =
                                            1.0 / 3.0 *
                                            (
                                                interpolatedValues[0] * pdfValues[0]
                                                +
                                                interpolatedValues[2] * pdfValues[2]
                                                +
                                                interpolatedValues[3] * pdfValues[3]
                                            );

                                            sumPDFData[spdi] += areaTr * (meanHeight0 + meanHeight1);

                                            if(spdi == cDotIndex)
                                            {

                                                scalar meanHeight0OmegaCdot =
                                                1.0 / 3.0
                                                *
                                                (
                                                    //interpolatedValues[0] * pdfValues[0] * cMinus
                                                    //+
                                                    //interpolatedValues[1] * pdfValues[1] * cMinus
                                                    //+
                                                    //interpolatedValues[2] * pdfValues[2] * cPlus
                                                    interpolatedValues[0] * pdfValues[0] 
                                                    +
                                                    interpolatedValues[1] * pdfValues[1] 
                                                    +
                                                    interpolatedValues[2] * pdfValues[2] 
                                                );

                                                scalar meanHeight1OmegaCdot =
                                                1.0 / 3.0 *
                                                (
                                                    //interpolatedValues[0] * pdfValues[0] * cMinus
                                                    //+
                                                    //interpolatedValues[2] * pdfValues[2] * cPlus
                                                    //+
                                                    //interpolatedValues[3] * pdfValues[3] * cPlus
                                                    interpolatedValues[0] * pdfValues[0]
                                                    +
                                                    interpolatedValues[2] * pdfValues[2]
                                                    +
                                                    interpolatedValues[3] * pdfValues[3]
                                                );

                                                sumPDFCOmegaDot += areaTr * (meanHeight0OmegaCdot + meanHeight1OmegaCdot);
                                            }

                                        }


                                        scalar meanPDFHeight0 = 1.0 / 3.0 * (pdfValues[0] + pdfValues[1] + pdfValues[2]);
                                        scalar meanPDFHeight1 = 1.0 / 3.0 * (pdfValues[0] + pdfValues[2] + pdfValues[3]);

                                        sumPDF += areaTr * (meanPDFHeight0 + meanPDFHeight1);

                                        totTableLabel++;

                                    }

                                }

                                forAll(segregatedTableData, si)
                                {
                                    segregatedTableData[si][curSegregatedLabel] = sumPDFData[si]/(sumPDF+VSMALL);
                                }

                                segregatedCOmegaDot[curSegregatedLabel] = sumPDFCOmegaDot/(sumPDF+VSMALL);

                            }

                            curSegregatedLabel++;

                            Info << "Segregated table generation is at " << scalar(curSegregatedLabel-1)/scalar(segregatedTableSize)*100 << "%" << endl;

                        }
                    }
                }
            }
        }
    }
}

meanError /= scalar(curSegregatedLabel);

Info << "END, making segregation data, mean error is: " << meanError*100 << "%" << endl;
