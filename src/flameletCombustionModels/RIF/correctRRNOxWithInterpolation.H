                scalar pdfMinus 
                = 
                useApproximatedPow_?
                fastPdf(alpha, beta, zArrayInterp_[0])
                :
                pdf(alpha, beta, zArrayInterp_[0]);


                for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                {

                    scalar deltaZ = (zArrayInterp_[izi] - zArrayInterp_[izi-1]);

/*
                    scalar pdfPlus = pdf(alpha, beta, zArrayInterp_[izi]);
                    scalar pdfMinus = pdf(alpha, beta, zArrayInterp_[izi-1]);
*/

                    scalar pdfPlus = 
                    useApproximatedPow_?
                    fastPdf(alpha, beta, zArrayInterp_[izi])
                    :
                    pdf(alpha, beta, zArrayInterp_[izi]);

                    estZ +=  0.5 *  deltaZ *
                    (
                        pdfPlus * zArrayInterp_[izi]
                       + pdfMinus * zArrayInterp_[izi-1]
                    );

                    RRNOCFD[CFDcelli] += 0.5 * deltaZ *
                    (
                        pdfPlus * RRNOForPDF_[izi]
                      + pdfMinus * RRNOForPDF_[izi-1]
                    );

                    RRNO2CFD[CFDcelli] += 0.5 * deltaZ *
                    (
                        pdfPlus * RRNO2ForPDF_[izi]
                      + pdfMinus * RRNO2ForPDF_[izi-1]
                    );

                    RRN2OCFD[CFDcelli] += 0.5 * deltaZ *
                    (
                        pdfPlus * RRN2OForPDF_[izi]
                      + pdfMinus * RRN2OForPDF_[izi-1]
                    );

                    pdfIntegral +=   0.5 *  deltaZ * (pdfPlus  + pdfMinus);
                    
                    pdfMinus = pdfPlus;                    
                    
                }
