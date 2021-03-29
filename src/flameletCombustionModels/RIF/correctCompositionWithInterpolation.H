
                scalar pdfMinus
                =
                useApproximatedPow_?
                fastPdf(alpha, beta, zArrayInterp_[0])
                :
                pdf(alpha, beta, zArrayInterp_[0]);


                for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                {
                        scalar pdfPlus =
                        useApproximatedPow_?
                        fastPdf(alpha, beta, zArrayInterp_[izi])
                        :
                        pdf(alpha, beta, zArrayInterp_[izi]);

                    if(zArrayInterp_[izi] < zMaxForIntegral && zArrayInterp_[izi]  > zMinForIntegral)
                    {

                        //scalar deltaZ = (zArrayInterp_[izi] - zArrayInterp_[izi-1]);
                        //scalar pdfPlus = pdf(alpha, beta, zArrayInterp_[izi]);


                        estZ +=  0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * zArrayInterp_[izi]
                           + pdfMinus * zArrayInterp_[izi-1]
                        );

                        YCFD[fuelIndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus *  virtualFuelZForPDF_[izi]
                           + pdfMinus * virtualFuelZForPDF_[izi-1]
                        );

                        YCFD[co2IndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualCO2ZForPDF_[izi]
                          + pdfMinus * virtualCO2ZForPDF_[izi-1]
                        );

                        YCFD[coIndexCFD_][CFDcelli] += 0.5 * deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualCOZForPDF_[izi]
                          + pdfMinus * virtualCOZForPDF_[izi-1]
                        );

                        YCFD[h2oIndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualH2OZForPDF_[izi]
                          + pdfMinus * virtualH2OZForPDF_[izi-1]
                        );

                        YCFD[o2IndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualO2ZForPDF_[izi]
                          + pdfMinus * virtualO2ZForPDF_[izi-1]
                        );

                        YCFD[n2IndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualN2ZForPDF_[izi]
                          + pdfMinus * virtualN2ZForPDF_[izi-1]
                        );

                        YCFD[h2IndexCFD_][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * virtualH2ZForPDF_[izi]
                          + pdfMinus * virtualH2ZForPDF_[izi-1]
                        );



                        forAll(outputSpeciesIndexes_, ns)
                        {

                            Youtput[ns][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                            (
                                pdfPlus * YOutputForPDF_[ns][izi]
                              + pdfMinus *YOutputForPDF_[ns][izi-1]
                            );


                        }

                        if(integrateSootInBetaPDF_)
                        {

                            sootCFD[CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                            (
                                pdfPlus * sootForPDF_[izi]
                              + pdfMinus * sootForPDF_[izi-1]
                            );


                            nsootCFD[CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                            (
                                pdfPlus * nsootForPDF_[izi]
                              + pdfMinus * nsootForPDF_[izi-1]
                            );

                            fvCFD[CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                            (
                                pdfPlus * fvForPDF_[izi]
                              + pdfMinus * fvForPDF_[izi-1]
                            );

                        }

                        pdfIntegral +=   0.5 *  deltaZArrayInterp_[izi-1] * (pdfPlus  + pdfMinus);

                    }
                        pdfMinus = pdfPlus;

                }

