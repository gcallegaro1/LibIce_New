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
                    mag(deltah[celli])/mag(h()[celli]+SMALL) < Cbvar_
                )
                {
                    nLimitedHDelta++;
                    ba1h[celli] = 0;
                }
                else
                {
                    ba1h[celli] =  rho()[celli]*coeffsMEPDF[nf] * (p0[celli] * cah[0][celli] + p1[celli] * cah[1][celli])/deltah[celli];
                    nComputedH++;
                }
            }
