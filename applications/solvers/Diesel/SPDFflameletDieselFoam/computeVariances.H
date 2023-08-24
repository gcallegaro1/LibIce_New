
            forAll(SPDFZ2, celli)
            {
                scalar meanZ = 0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                    meanZ += SPDFZ[ns][celli];
                }

                meanZ /= nStochasticFields;

                scalar sumSquare = 0.0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                    sumSquare += ::sqr(SPDFZ[ns][celli] - meanZ);
                }

                SPDFZ2[celli] = sumSquare / nStochasticFields;

            }

            SPDFZ2.correctBoundaryConditions();



            forAll(SPDFc2, celli)
            {
                scalar meanC = 0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                    meanC += SPDFc[ns][celli];
                }

                meanC /= nStochasticFields;

                scalar sumSquare = 0.0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                    sumSquare += ::sqr(SPDFc[ns][celli] - meanC);
                }

                SPDFc2[celli] = sumSquare / nStochasticFields;

            }

            SPDFc2.correctBoundaryConditions();

            forAll(SPDFT2, celli)
            {
                scalar meanT = 0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                     meanT += SPDFT[ns][celli];
                }

                meanT /= nStochasticFields;

                scalar sumSquare = 0.0;

                for(label ns = 0; ns < nStochasticFields; ns++)
                {
                    sumSquare += ::sqr(SPDFT[ns][celli] - meanT);
                }

                SPDFT2[celli] = sumSquare / nStochasticFields;

            }
