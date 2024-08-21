                volScalarField deltaY = (Y0.oldTime() - Y1.oldTime());
                volScalarField ba1Y = rho()*coeffsMEPDF[nf] * (p0 * ca[0][i] + p1 * ca[1][i]);

                label nLimitedY = 0;
                label nComputedY = 0;
                label nLimitedYZ = 0;
                label nLimitedYDelta = 0;
                label nLimitedYDeltaZ = 0;

                scalar maxRatioY = -GREAT;
                scalar minRatioY = GREAT;

                forAll(ba1Y, celli)
                {
                    if
                    (
                        mag(deltaY[celli])/(Y()[i][celli]+SMALL) < Cbvar_
                    )
                    {
                        ba1Y[celli] = 0;
                        nLimitedYDelta++;
                    }
                    else
                    {
                        nComputedY++;
                        ba1Y[celli] /= deltaY[celli];
                    }
                }