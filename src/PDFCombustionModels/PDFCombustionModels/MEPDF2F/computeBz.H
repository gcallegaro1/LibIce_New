        volScalarField ba1Z = rho()*coeffsMEPDF[nf] * (p0 * caZ[0]+ p1 * caZ[1]);
        volScalarField deltaZBa = Z0.oldTime() - Z1.oldTime();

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
                    deltaZBa[celli] = GREAT;
                }
                else
                {
                    // do nothing, but theoretically limit the ba with mixing term
                }
            }
        }

        ba1Z /= deltaZBa;
