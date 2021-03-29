
                const scalarField& zArrayInterp = flamelets[0]->zArrayInterp();
                
                scalar pdfMinus
                =
                flamelets[0]->useApproximatedPow()?
                fastPdf(alpha, beta, zArrayInterp[0])
                :
                pdf(alpha, beta, zArrayInterp[0]);

                const scalarField& deltaZArrayInterp = flamelets[0]->deltaZArrayInterp();

                for(label izi = 1; izi < zArrayInterp.size() ; izi++)
                {

                    scalar pdfPlus =
                        flamelets[0]->useApproximatedPow()?
                        fastPdf(alpha, beta, zArrayInterp[izi])
                        :
                        pdf(alpha, beta, zArrayInterp[izi]);

                    if(zArrayInterp[izi] < zMaxForIntegral && zArrayInterp[izi]  > zMinForIntegral)
                    {

                        scalar halfDz = 0.5 *  deltaZArrayInterp[izi-1];

                        estZ +=  halfDz *
                        (
                            pdfPlus * zArrayInterp[izi]
                          + pdfMinus * zArrayInterp[izi-1]
                        );

/*
                        for(label nf = 0; nf < nFlamelets_; nf++)
                        {

                            if
                            (        
                                nf == 0
                                ||
                                (nf > 0 && activeFlamelets[nf])
                            )
*/
                        
                        forAll(activeFlameletsId, ai)
                        {
                            
                            label nf = activeFlameletsId[ai];

                            {
                                scalar hdzIf = halfDz * If[nf][CFDcelli];

                                YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus *  flamelets[nf]->virtualFuelZForPDF()[izi]
                                   + pdfMinus * flamelets[nf]->virtualFuelZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualCO2ZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualCO2ZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->coIndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualCOZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualCOZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualH2OZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualH2OZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualO2ZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualO2ZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->n2IndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualN2ZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualN2ZForPDF()[izi-1]
                                );

                                YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->virtualH2ZForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->virtualH2ZForPDF()[izi-1]
                                );

                                forAll(flamelets[nf]->outputSpeciesIndexes(), ns)
                                {

                                    Youtput[ns][CFDcelli] += hdzIf *
                                    (
                                        pdfPlus * flamelets[nf]->YOutputForPDF()[ns][izi]
                                      + pdfMinus *flamelets[nf]->YOutputForPDF()[ns][izi-1]
                                    );


                                }

                                if(flamelets[nf]->integrateSootInBetaPDF())
                                {

                                    sootCFD[CFDcelli] += hdzIf *
                                    (
                                        pdfPlus * flamelets[nf]->sootForPDF()[izi]
                                      + pdfMinus * flamelets[nf]->sootForPDF()[izi-1]
                                    );


                                    nsootCFD[CFDcelli] += hdzIf *
                                    (
                                        pdfPlus * flamelets[nf]->nsootForPDF()[izi]
                                      + pdfMinus * flamelets[nf]->nsootForPDF()[izi-1]
                                    );

                                    fvCFD[CFDcelli] += hdzIf *
                                    (
                                        pdfPlus * flamelets[nf]->fvForPDF()[izi]
                                      + pdfMinus * flamelets[nf]->fvForPDF()[izi-1]
                                    );

                                }

                                RRNOCFD[CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->RRNOForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->RRNOForPDF()[izi-1]
                                );

                                RRNO2CFD[CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->RRNO2ForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->RRNO2ForPDF()[izi-1]
                                );

                                RRN2OCFD[CFDcelli] += hdzIf *
                                (
                                    pdfPlus * flamelets[nf]->RRN2OForPDF()[izi]
                                  + pdfMinus * flamelets[nf]->RRN2OForPDF()[izi-1]
                                );
                            }
                        }

                        pdfIntegral +=   halfDz * (pdfPlus  + pdfMinus);

                    }

                    pdfMinus = pdfPlus;

                }

