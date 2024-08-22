            volScalarField deltaY = (Y0.oldTime() - Y1.oldTime());
            volScalarField ba1Y = rho()*coeffsMEPDF[nf] * (p0 * ca[0][i] + p1 * ca[1][i]);

            forAll(ba1Y, celli)
            {
                if(Y()[i][celli] < minYBa_)
                {
                    ba1Y[celli] = 0;
                }
                else
                {
                    if
                    (
                        mag(deltaY[celli])/(Y()[i][celli]+SMALL) < Cbvar_
                    )
                    {
                        ba1Y[celli] = 0;
                    }
                    else
                    {
                        ba1Y[celli] /= deltaY[celli];

                        scalar mixTerm =
                                        rho()[celli]*0.5 * Cphi_ * invTauT[celli]
                                        *
                                        min
                                        (
                                            mag
                                            (
                                                (p0[celli]*Y()[i][celli] - p0[celli]*Y0[celli])
                                            )
                                            ,
                                            mag
                                            (
                                                (p1[celli]*Y()[i][celli] - p1[celli]*Y1[celli])
                                            )
                                        );

                        if(mag(ba1Y[celli]) > CbLim_*mixTerm)
                        {
                            ba1Y[celli] = (ba1Y[celli])/mag(ba1Y[celli])*CbLim_*mag(mixTerm);
                        }

                    }
                }
            }
/*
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
                    if(mag(ba1Y[celli]) > SMALL)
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

                            scalar mixTerm =
                                            rho()[celli]*0.5 * Cphi_ * invTauT[celli]
                                            *
                                            min
                                            (
                                                mag
                                                (
                                                    (p0[celli]*Y()[i][celli] - p0[celli]*Y0[celli])
                                                )
                                                ,
                                                mag
                                                (
                                                    (p1[celli]*Y()[i][celli] - p1[celli]*Y1[celli])
                                                )
                                            );

                            if(mag(ba1Y[celli]) > CbLim_*mixTerm)
                            {
                                ba1Y[celli] = (ba1Y[celli])/mag(ba1Y[celli])*CbLim_*mag(mixTerm);
                            }
                        }
                    }
                    else
                    {
                        ba1Y[celli] = 0.0;
                    }
                }
*/
