        volScalarField ba1H = rho()*(p0 * cah[0] + p1 * cah[1]);
        volScalarField deltaH = h0.oldTime() - h1.oldTime();

        forAll(ba1H, celli)
        {
            if
            (
                mag(deltaH[celli])/(hForMix[celli]+SMALL) < Cbvar_
            )
            {
                deltaH[celli] = GREAT;
            }
            else
            {
                // do nothing, but theoretically limit the ba with mixing term
            }
        }

        ba1H /= deltaH;
