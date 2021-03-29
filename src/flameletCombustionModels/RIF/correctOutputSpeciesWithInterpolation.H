                for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                {

                    scalar deltaZ = (zArrayInterp_[izi] - zArrayInterp_[izi-1]);
                    scalar pdfPlus = pdf(alpha, beta, zArrayInterp_[izi]);
                    scalar pdfMinus = pdf(alpha, beta, zArrayInterp_[izi-1]);

                    estZ +=  0.5 *  deltaZ *
                    (
                        pdfPlus * zArrayInterp_[izi]
                       + pdfMinus * zArrayInterp_[izi-1]
                    );

                    forAll(YoutputCFD, ns)
                    {

                        YoutputCFD[ns][CFDcelli] += 0.5 * deltaZ *
                        (
                            pdfPlus * YOutputForPDF[ns][izi]
                          + pdfMinus * YOutputForPDF[ns][izi-1]
                        );


                    }

                    pdfIntegral +=   0.5 *  deltaZ * (pdfPlus  + pdfMinus);

                }
