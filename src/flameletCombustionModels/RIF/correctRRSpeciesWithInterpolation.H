
                scalar pdfMinus =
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


                        estZ +=  0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus * zArrayInterp_[izi]
                           + pdfMinus * zArrayInterp_[izi-1]
                        );

                        forAll(RRSpeciesIndexes_, ns)
                        {

                            RRiCFD[ns][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                            (
                                pdfPlus * RRSpeciesForPDF_[ns][izi]
                              + pdfMinus * RRSpeciesForPDF_[ns][izi-1]
                            );


                        }

                        pdfIntegral +=   0.5 *  deltaZArrayInterp_[izi-1] * (pdfPlus  + pdfMinus);

                    }

                    pdfMinus = pdfPlus;

                }

