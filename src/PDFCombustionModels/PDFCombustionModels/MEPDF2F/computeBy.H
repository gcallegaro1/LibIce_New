                volScalarField ba1Y = rho()*coeffsMEPDF[nf] * (p0 * ca[0][i] + p1 * ca[1][i]);
                volScalarField deltaY = (Y0.oldTime() - Y1.oldTime());

                forAll(ba1Y, celli)
                {
                    {
                        if
                        (
                            mag(deltaY[celli])/(Y()[i][celli]+SMALL) < Cbvar_
                        )
                        {
                            deltaY[celli] = GREAT;
                        }
                        else
                        {
                            // do nothing, but theoretically limit the ba with mixing term
                        }
                    }
                }

                ba1Y /= deltaY;
