    /*
    forAll(ca, nf)
    {
        forAll(ca[nf], ns)
        {
            ca[nf][ns] = nut * fvc::grad(MEPDFFields()[nf].Y()[ns]) & fvc::grad(MEPDFFields()[nf].Y()[ns]);
        }
    }

    forAll(caZ, nf)
    {
        caZ[nf] = nut * fvc::grad(MEPDFFields()[nf].Z()) & fvc::grad(MEPDFFields()[nf].Z());
    }

    forAll(cah, nf)
    {
        cah[nf] = nut * fvc::grad(MEPDFFields()[nf].h()) & fvc::grad(MEPDFFields()[nf].h());
    }
    */


    dimensionedScalar dtVar = Z().mesh().time().deltaT()/scalar(nVarMixIter_);

    volScalarField timeRatio = -0.5 * Cphi_ * turbulence().epsilon()/turbulence().k() * dtVar;

    PtrList<PtrList<volScalarField>> ca(nMEPDFFields);

    forAll(ca, nf)
    {
        ca.set
        (
            nf,
            new PtrList<volScalarField>(Y().size())
        );

        forAll(ca[nf], ns)
        {
            ca[nf].set
            (
                ns,
                new volScalarField
                (
                    (
                        nut
                    )
                    *
                    (
                        fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)")
                    )
                )
            );
        }
    }

    PtrList<volScalarField> caZ(nMEPDFFields);

    forAll(caZ, nf)
    {
        caZ.set
        (
            nf,
            new volScalarField
            (
                (
                    nut
                )
                *
                (
                    fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)")
                )
            )
        );
    }

    PtrList<volScalarField> cah(nMEPDFFields);

    forAll(cah, nf)
    {
        cah.set
        (
            nf,
            new volScalarField
            (
                (
                    //thermophysicalTransport().alphaEff()
                    nut
                )
                *
                (
                    fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)")
                )
            )
        );
    }


    for(label nt = 0; nt < nVarMixIter_; nt++)
    {

        Info << "Variance and mixing, iteration " << nt+1 << endl;

        if(nt > 0)
        {
            forAll(ca, nf)
            {
                forAll(ca[nf], ns)
                {
                    ca[nf][ns] = nut * fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)");
                }
            }

            forAll(caZ, nf)
            {
                caZ[nf] = nut * fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)");
            }

            forAll(cah, nf)
            {
                cah[nf] = nut * fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)");
            }
        }

        //const volScalarField& p0 = MEPDFFields()[0].p();
        //const volScalarField& p1 = MEPDFFields()[1].p();

        for(label nf = 0; nf < nMEPDFFields; nf++)
        {
            PtrList<volScalarField>& pY = MEPDFFields_[nf].pY();
            PtrList<volScalarField>& Yf = MEPDFFields_[nf].Y();

            volScalarField& pZi = MEPDFFields()[nf].pZ();
            volScalarField& pi = MEPDFFields()[nf].p();
            volScalarField& Zi = MEPDFFields()[nf].Z();

            const volScalarField& Z0 = MEPDFFields()[0].Z();
            const volScalarField& Z1 = MEPDFFields()[1].Z();

            volScalarField ba1Z = coeffsMEPDF[nf] * (p0 * caZ[0]+ p1 * caZ[1]);

            forAll(ba1Z, celli)
            {
                if(Z()[celli] < 1e-4)
                {
                    ba1Z[celli] = 0;
                }
                /*
                else if
                (
                    mag(deltaZ[celli])/(Z()[celli]+SMALL) < Cbvar_
                )
                {
                    ba1Z[celli] = 0;
                }
                */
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
                                        0.5 * Cphi_ * invTauT[celli]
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
                            ba1Z[celli] = (ba1Z[celli])/mag(ba1Z[celli])*CbLim_*mixTerm;
                        }

                    }
                }
            }

            volScalarField deltaBaZ = ba1Z*dtVar;
            pZi += ba1Z*dtVar;

            pZi = pi*Z() + (pZi - pi*Z()) * exp(timeRatio);
            
            forAll(Zi, celli)
            {
                if(pi[celli] > SMALL)
                {
                    Zi[celli] = pZi[celli] / pi[celli];
                }
            }   

            /*
            Info << "Field " << nf << ", updated ba Z, max = " << max(Zi).value() << ", min = " << min(Zi).value()
                << ", max delta ba = " << max(deltaBaZ).value() << ", min delta ba = " << min(deltaBaZ).value()
                << endl;
            */
            
            volScalarField sumPY = 0.0*pY[0];

            forAll(pY, i)
            {

                volScalarField& Yi = Yf[i];

                const volScalarField& Y0 = MEPDFFields_[0].Y()[i];
                const volScalarField& Y1 = MEPDFFields_[1].Y()[i];

                const volScalarField& pY0 = MEPDFFields_[0].pY()[i];
                const volScalarField& pY1 = MEPDFFields_[1].pY()[i];

                volScalarField deltaY = (Y0.oldTime() - Y1.oldTime());

                volScalarField& pYi = MEPDFFields_[nf].pY()[i];

                volScalarField ba1Y = coeffsMEPDF[nf] * (p0 * ca[0][i] + p1 * ca[1][i]);

                label nLimitedY = 0;
                label nComputedY = 0;
                label nLimitedYZ = 0;
                label nLimitedYDelta = 0;
                label nLimitedYDeltaZ = 0;

                scalar maxRatioY = -GREAT;
                scalar minRatioY = GREAT;

                /*
                forAll(ba1Y, celli)
                {
                    if(Z()[celli] < 1e-4)
                    {
                        ba1Y[celli] = 0;
                        nLimitedYZ++;
                    }
                    else
                    {
                        if
                        (
                            mag(deltaY[celli])/(Y()[i][celli]+SMALL) < Cbvar_
                            ||
                            deltaY[celli] < 1e-6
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
                                            0.5 * Cphi_ * invTauT[celli]
                                            *
                                            min
                                            (
                                                mag
                                                (
                                                    p0[celli]*Y()[i][celli] - pY0[celli]
                                                )
                                                ,
                                                mag
                                                (
                                                    p1[celli]*Y()[i][celli] - pY1[celli]
                                                )
                                            );

                            if(mag(ba1Y[celli]) > CbLim_*mixTerm)
                            {
                                nLimitedY++;
                                ba1Y[celli] = (ba1Y[celli])/mag(ba1Y[celli])*CbLim_*mixTerm;
                            }

                        }
                    }
                }
                */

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

                volScalarField deltaBa = ba1Y*dtVar;
                volScalarField deltaMix = pi*Y()[i] + (pYi - pi*Y()[i]) * exp(timeRatio) - pYi;

                forAll(deltaBa, celli)
                {
                    if(mag(deltaBa[celli]) > CbLim_*mag(deltaMix[celli]))
                    {
                        nLimitedY++;
                        deltaBa[celli] = CbLim_*mag(deltaBa[celli])/deltaBa[celli] * mag(deltaMix[celli]);
                    }
                }


                //pYi += ba1Y*dtVar;

                pYi += deltaBa;
                pYi = pi*Y()[i] + (pYi - pi*Y()[i]) * exp(timeRatio);

                //Yi = pYi / pi;

                forAll(Zi, celli)
                {
                    if(pi[celli] > SMALL)
                    {
                        Yi[celli] = pYi[celli] / pi[celli];
                    }
                }   


                sumPY += pYi;
                
                /*
                Info << "Field " << nf << ", updated ba " << Y()[i].name() << ", max = " << max(Yi).value() << ", min = " << min(Yi).value()
                << ", max delta ba = " << max(deltaBa).value() << ", min delta ba = " << min(deltaBa).value()
                << endl;

                reduce(nComputedY, sumOp<label>());
                reduce(nLimitedY, sumOp<label>());
                reduce(nLimitedYZ, sumOp<label>());
                reduce(nLimitedYDelta, sumOp<label>());
                reduce(nLimitedYDeltaZ, sumOp<label>());

                Info << Y()[i].name() << " ba1 computed in : " << nComputedY  << " cells, limited in : " << nLimitedY << ", cells, N comp = " << nComputedY-nLimitedY
                     << ", nLimitedYZ = " << nLimitedYZ << ", nLimitedYDelta = " << nLimitedYDelta
                     << ", nLimitedYDeltaZ = " << nLimitedYDeltaZ
                     << endl;
                
                */
                
            }

            //Info << "Field: " << nf << ", sumPY max = " << max(sumPY).value() << ", sumPY min = " << min(sumPY).value() << endl;
            //Info << "Field: " << nf << ", PY max = " << max(pi).value() << ", PY min = " << min(pi).value() << endl;


            volScalarField& pMhi = MEPDFFields()[nf].ph();
            volScalarField& hi = MEPDFFields()[nf].h();

            volScalarField& ph0 = MEPDFFields()[0].ph();
            volScalarField& ph1 = MEPDFFields()[1].ph();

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
                dimensionedScalar("zero", dimEnergy/dimMass/dimTime, 0.0),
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

            /*
            forAll(ba1h, celli)
            {
                if(Z()[celli] < 1e-4)
                {
                    ba1h[celli] = 0;
                    nLimitedHZ++;
                }
                else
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
                        ba1h[celli] =  coeffsMEPDF[nf] * (p0[celli] * cah[0][celli] + p1[celli] * cah[1][celli])/deltah[celli];

                        nComputedH++;

                        scalar mixTerm =
                                        0.5 * Cphi_ * invTauT[celli]
                                        *
                                        min
                                        (
                                            mag
                                            (
                                                (p0[celli]*hForMix[celli] - ph0[celli])
                                            )
                                            ,
                                            mag
                                            (
                                                (p1[celli]*hForMix[celli] - ph1[celli])
                                            )
                                        );

                        if(mag(ba1h[celli]) > CbLim_*mixTerm)
                        {
                            nLimitedH++;
                            ba1h[celli] = (ba1h[celli])/mag(ba1h[celli])*CbLim_*mixTerm;
                        }

                    }
                }

            }
            */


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
                    ba1h[celli] =  coeffsMEPDF[nf] * (p0[celli] * cah[0][celli] + p1[celli] * cah[1][celli])/deltah[celli];
                    nComputedH++;
                }
            }

            volScalarField deltaBah = ba1h*dtVar;
            volScalarField deltaHMix = pi*hForMix + (pMhi - pi*hForMix) * exp(timeRatio) - pMhi;

            forAll(deltaBah, celli)
            {
                if(mag(deltaBah[celli]) > CbLim_*mag(deltaHMix[celli]))
                {
                    deltaBah[celli] = CbLim_*mag(deltaBah[celli])/deltaBah[celli] * mag(deltaHMix[celli]);
                    nLimitedH++;
                }
            }


            pMhi += deltaBah;

            pMhi = pi*hForMix + (pMhi - pi*hForMix) * exp(timeRatio);

            //hi = pMhi / pi;

            forAll(hi, celli)
            {
                if(pi[celli] > SMALL)
                {
                    hi[celli] = pMhi[celli] / pi[celli];
                }
            }   

            
            /*
            Info << "Field " << nf << ", updated ba h, max = " << max(hi).value() << ", min = " << min(hi).value()
                << ", max delta ba = " << max(deltaBah).value() << ", min delta ba = " << min(deltaBah).value()
                << endl;

            reduce(nComputedH, sumOp<label>());
            reduce(nLimitedH, sumOp<label>());
            reduce(nLimitedHZ, sumOp<label>());
            reduce(nLimitedHDelta, sumOp<label>());
            reduce(nLimitedHDeltaZ, sumOp<label>());

            Info << "h ba1 computed in : " << nComputedH  << " cells, limited in : " << nLimitedH << ", cells, N comp = " << nComputedH-nLimitedH
                 << ", nLimitedYZ = " << nLimitedHZ << ", nLimitedYDelta = " << nLimitedHDelta
                 << ", nLimitedYDeltaZ = " << nLimitedHDeltaZ
                 << endl;
            */
            
            //volScalarField DTFromBa = ba1h * dtVar / MEPDFFields()[nf].Cp() / MEPDFFields()[nf].rho() / pi;
            
            /*
            Info << "DTFromBA dim = " << DTFromBa.dimensions()
                    << ", max DT = " << max(DTFromBa).value()
                    << ", min DT = " << min(DTFromBa).value() << endl;
            */

        }
    }
