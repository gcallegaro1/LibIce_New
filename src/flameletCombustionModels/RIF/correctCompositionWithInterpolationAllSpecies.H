
                scalar pdfMinus = pdf(alpha, beta, zArrayInterp_[0]);

                for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                {

                    scalar pdfPlus = pdf(alpha, beta, zArrayInterp_[izi]);

                    estZ +=  0.5 *  deltaZArrayInterp_[izi-1] *
                    (
                        pdfPlus * zArrayInterp_[izi]
                       + pdfMinus * zArrayInterp_[izi-1]
                    );

                    forAll(Y_, ns)
                    {

                        if(Y_[ns].name() == inertSpecie_)
                        {
                            inertIndex = ns;
                        }

                        YCFD[ns][CFDcelli] += 0.5 *  deltaZArrayInterp_[izi-1] *
                        (
                            pdfPlus *  YForPDF_[ns][izi]
                           + pdfMinus * YForPDF_[ns][izi-1]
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

                    pdfMinus = pdfPlus;

                }

