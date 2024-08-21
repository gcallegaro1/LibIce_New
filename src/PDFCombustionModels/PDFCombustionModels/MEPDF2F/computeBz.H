            volScalarField ba1Z = rho()*coeffsMEPDF[nf] * (p0 * caZ[0]+ p1 * caZ[1]);

            forAll(ba1Z, celli)
            {
                if(Z()[celli] < 1e-4)
                {
                    ba1Z[celli] = 0;
                }
                else
                {
                    if
                    (
                        mag(deltaZ[celli])/(Z()[celli]+SMALL) < Cbvar_
                    )
                    {
                        ba1Z[celli] = 0;
                    }
                    else
                    {
                        ba1Z[celli] /= deltaZ[celli];

                        scalar mixTerm =
                                        rho()[celli]*0.5 * Cphi_ * invTauT[celli]
                                        *
                                        min
                                        (
                                            mag
                                            (
                                                (p0[celli]*Z()[celli] - p0[celli]*Z0[celli])
                                            )
                                            ,
                                            mag
                                            (
                                                (p1[celli]*Z()[celli] - p1[celli]*Z1[celli])
                                            )
                                        );

                        if(mag(ba1Z[celli]) > CbLim_*mixTerm)
                        {
                            ba1Z[celli] = (ba1Z[celli])/mag(ba1Z[celli])*CbLim_*mag(mixTerm);
                        }

                    }
                }
            }