
        curZIndex = 0;

        for(label iz = 0; iz < zForSimpson.size(); iz++)
        {
            scalar pdfValue = flamelets[0]->useApproximatedPow()?
                            fastPdf(alpha, beta, zForSimpson[curZIndex])
                            :
                            pdf(alpha, beta, zForSimpson[curZIndex]);

            scalar prod = pdfValue*simpsonWeights[curZIndex]*simpsonDelta[curZIndex];

            pdfIntegral += prod;

            estZ += zForSimpson[curZIndex]*prod;
            
            Pout 
                << "pdf = " << pdfValue 
                << ", estZ = " << estZ 
                << ", pdfIntegral = " << pdfIntegral 
                << ", zForSimpson = " << zForSimpson[curZIndex] 
                << ", W = " << simpsonWeights[curZIndex] 
                << ", d = " << simpsonDelta[curZIndex]
                << ", Zi = " << Zi
                << endl;

            forAll(activeFlameletsId, ai)
            {

                label nf = activeFlameletsId[ai];

                {
                    scalar hdzIf = prod * If[nf][CFDcelli];

                    YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] += hdzIf * virtualFuelZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] += hdzIf * virtualCO2ZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->coIndexCFD()][CFDcelli] += hdzIf * virtualCOZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] += hdzIf * virtualH2OZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] += hdzIf * virtualO2ZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->n2IndexCFD()][CFDcelli] += hdzIf * virtualN2ZForSimpson[nf][curZIndex];

                    YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] += hdzIf * virtualH2ZForSimpson[nf][curZIndex];

                    forAll(flamelets[nf]->outputSpeciesIndexes(), ns)
                    {
                        Youtput[ns][CFDcelli] += hdzIf * YOutputForSimpson[nf][ns][curZIndex];
                    }

                    RRNOCFD[CFDcelli] += hdzIf * RRNOForSimpson[nf][curZIndex];

                    RRNO2CFD[CFDcelli] += hdzIf * RRNOForSimpson[nf][curZIndex];

                    RRN2OCFD[CFDcelli] += hdzIf * RRNOForSimpson[nf][curZIndex];

                }
            }

            curZIndex++;

        }
