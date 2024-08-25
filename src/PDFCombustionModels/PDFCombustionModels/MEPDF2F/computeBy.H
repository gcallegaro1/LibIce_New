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
                if(!computeBA_)
                {
                    ba1Y[celli] = 0.0;
                }
            }

            if(verbose_)
            {
                Info << "PRE Field : " << nf << ", specie " << Y()[i].name() << ", ba1Y max = " << max(ba1Y).value() << ", ba1Y min = " << min(ba1Y).value() << endl;
            }

            if(!computeBA_)
            {

                Info << "!computeBA_" << endl;

                volScalarField::Internal& iba = ba1Y;
                forAll(iba, celli)
                {
                    iba[celli] = 0.0;
                }
            }

            forAll(excludeZoneNames_, namei)
            {
                word curZoneName = excludeZoneNames_[namei];
                label zoneId = rho().mesh().cellZones().findZoneID(curZoneName);

                if(zoneId > -1)
                {
                    const cellZone& curZone = rho().mesh().cellZones()[zoneId];
                    forAll(curZone, czi)
                    {
                        label celli = curZone[czi];
                        ba1Y[celli] =  0.0;
                    }

                }
            }