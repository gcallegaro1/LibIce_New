

    PtrList<scalarField> spdfMass0(nStochasticFields);

    forAll(spdfMass0, nf)
    {
        spdfMass0.set
        (
            nf,
            new scalarField(Y.size(), 0.0)
        );
    }

    forAll(spdfMass0, nf)
    {
        forAll(spdfMass0[nf], ns)
        {
            spdfMass0[nf][ns] = (fvc::domainIntegrate(rho*SPDFY[nf][ns])).value();
        }
    }

    scalarField spdfeTot0(nStochasticFields, 0.0);

    forAll(spdfeTot0, nf)
    {
        forAll(rho, celli)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(SPDFY[nf], kk)
            {
                mixture += SPDFY[nf][kk][celli] * gasProperties[kk];
            }
            spdfeTot0[nf] += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], SPDFT[nf][celli]);
        }
    }

    reduce(spdfeTot0, sumOp<scalarField>());


