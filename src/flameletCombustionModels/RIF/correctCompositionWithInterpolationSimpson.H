


                //for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                for(label izi = 2; izi < zArrayInterp_.size() ; izi+=3)
                {
                
                    scalar hSimpson = zArrayInterp_[izi]-zArrayInterp_[izi-2];
                
                    scalar pdf0 =
                        useApproximatedPow_?
                        fastPdf(alpha, beta, zArrayInterp_[izi-2])
                        :
                        pdf(alpha, beta, zArrayInterp_[izi-2]);

                    scalar pdf1 =
                        useApproximatedPow_?
                        fastPdf(alpha, beta, zArrayInterp_[izi-1])
                        :
                        pdf(alpha, beta, zArrayInterp_[izi-1]);

                    scalar pdf2 =
                        useApproximatedPow_?
                        fastPdf(alpha, beta, zArrayInterp_[izi])
                        :
                        pdf(alpha, beta, zArrayInterp_[izi]);
                    
                    scalar oneThird = 1.0/6.0;

                    {

                        estZ +=  oneThird *  hSimpson *
                        (
                            pdf0 * zArrayInterp_[izi-2]
                           + 4.0 * pdf1 * zArrayInterp_[izi-1]
                           + pdf2 * zArrayInterp_[izi]
                        );

                        YCFD[fuelIndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualFuelZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualFuelZForPDF_[izi-1]
                           + pdf2 * virtualFuelZForPDF_[izi]
                        );

                        YCFD[co2IndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualCO2ZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualCO2ZForPDF_[izi-1]
                           + pdf2 * virtualCO2ZForPDF_[izi]
                        );

                        YCFD[coIndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualCOZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualCOZForPDF_[izi-1]
                           + pdf2 * virtualCOZForPDF_[izi]
                        );

                        YCFD[h2oIndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualH2OZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualH2OZForPDF_[izi-1]
                           + pdf2 * virtualH2OZForPDF_[izi]
                        );

                        YCFD[o2IndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualO2ZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualO2ZForPDF_[izi-1]
                           + pdf2 * virtualO2ZForPDF_[izi]
                        );

                        YCFD[n2IndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualN2ZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualN2ZForPDF_[izi-1]
                           + pdf2 * virtualN2ZForPDF_[izi]
                        );

                        YCFD[h2IndexCFD_][CFDcelli] +=  oneThird *  hSimpson *
                        (
                            pdf0 * virtualH2ZForPDF_[izi-2]
                           + 4.0 * pdf1 * virtualH2ZForPDF_[izi-1]
                           + pdf2 * virtualH2ZForPDF_[izi]
                        );

                        forAll(outputSpeciesIndexes_, ns)
                        {

                            Youtput[ns][CFDcelli] +=  oneThird *  hSimpson *
                            (

                                pdf0 * YOutputForPDF_[ns][izi-2]
                               + 4.0 * pdf1 * YOutputForPDF_[ns][izi-1]
                               + pdf2 * YOutputForPDF_[ns][izi]
                            );

                        }

                        if(integrateSootInBetaPDF_)
                        {

                            sootCFD[CFDcelli] +=  oneThird *  hSimpson *
                            (

                                pdf0 * sootForPDF_[izi-2]
                               + 4.0 * pdf1 * sootForPDF_[izi-1]
                               + pdf2 * sootForPDF_[izi]
                            );


                            nsootCFD[CFDcelli] +=  oneThird *  hSimpson *
                            (
                                pdf0 * nsootForPDF_[izi-2]
                               + 4.0 * pdf1 * nsootForPDF_[izi-1]
                               + pdf2 * nsootForPDF_[izi]
                            );

                            fvCFD[CFDcelli] +=  oneThird *  hSimpson *
                            (
                                pdf0 * fvForPDF_[izi-2]
                               + 4.0 * pdf1 * fvForPDF_[izi-1]
                               + pdf2 * fvForPDF_[izi]
                            );

                        }

                        pdfIntegral +=    oneThird *  hSimpson * (pdf0 + 4*pdf1 + pdf2);

                    }
                    
                }

