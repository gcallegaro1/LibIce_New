            volScalarField ba1h
            (
                IOobject
                (
                    "ba1h",
                    h().mesh().time().timeName(),
                    h().mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                h().mesh(),
                dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );

            label nLimitedH = 0;
            label nComputedH = 0;
            scalar minRatioH = GREAT;
            scalar maxRatioH = -GREAT;

            label nLimitedHZ = 0;
            label nLimitedHDelta = 0;
            label nLimitedHDeltaZ = 0;

            bool computedDeltaH = false;

            forAll(ba1h, celli)
            {

                if
                (
                    deltaTemp[celli] < minDTBa_
                )
                {
                    nLimitedHDelta++;
                    ba1h[celli] = 0;
                }
                else
                {
                    ba1h[celli] =  rho()[celli] * coeffsMEPDF[nf] * (p0[celli] * cah[0][celli] + p1[celli] * cah[1][celli])/deltah[celli];

                    scalar mixTerm =
                                    rho()[celli]* 0.5 * Cphi_ * invTauT[celli]
                                    *
                                    min
                                    (
                                        mag
                                        (
                                            (p0[celli]*hForMix[celli] - p0[celli]*h0[celli])
                                        )
                                        ,
                                        mag
                                        (
                                            (p1[celli]*hForMix[celli] - p1[celli]*h1[celli])
                                        )
                                    );

                    if(mag(ba1h[celli]) > CbLim_*mixTerm)
                    {
                        ba1h[celli] = (ba1h[celli])/(mag(ba1h[celli]))*CbLim_*mag(mixTerm);
                    }

                    nComputedH++;

                }
            }

            if(!computeBA_)
            {
                forAll(ba1h, celli)
                {
                    ba1h[celli] = 0.0;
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
                        ba1h[celli] =  0.0;
                    }

                }
            }