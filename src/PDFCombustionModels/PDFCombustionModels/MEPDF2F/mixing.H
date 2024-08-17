
    dimensionedScalar dtVar = Z().mesh().time().deltaT()/scalar(nVarMixIter_);

    volScalarField timeRatio = -0.5 * Cphi_ * turbulence().epsilon()/turbulence().k() * dtVar;

    for(label nt = 0; nt < nVarMixIter_; nt++)
    {

        Info << "Variance and mixing, iteration " << nt+1 << endl;

        for(label nf = 0; nf < nMEPDFFields; nf++)
        {
            PtrList<volScalarField>& pY = MEPDFFields_[nf].pY();
            PtrList<volScalarField>& Yf = MEPDFFields_[nf].Y();

            volScalarField& pZi = MEPDFFields()[nf].pZ();
            volScalarField& pi = MEPDFFields()[nf].p();
            volScalarField& Zi = MEPDFFields()[nf].Z();

            const volScalarField& Z0 = MEPDFFields()[0].Z();
            const volScalarField& Z1 = MEPDFFields()[1].Z();

            pZi = pi*Z() + (pZi - pi*Z()) * exp(timeRatio);

            forAll(Zi, celli)
            {
                if(pi[celli] > SMALL)
                {
                    Zi[celli] = pZi[celli] / pi[celli];
                }
            }

            volScalarField sumPY = 0.0*pY[0];

            forAll(pY, i)
            {

                volScalarField& Yi = Yf[i];

                const volScalarField& Y0 = MEPDFFields_[0].Y()[i];
                const volScalarField& Y1 = MEPDFFields_[1].Y()[i];

                const volScalarField& pY0 = MEPDFFields_[0].pY()[i];
                const volScalarField& pY1 = MEPDFFields_[1].pY()[i];
                volScalarField& pYi = MEPDFFields_[nf].pY()[i];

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
