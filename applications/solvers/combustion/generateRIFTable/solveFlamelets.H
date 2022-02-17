    //updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
    scalarField fuelMass(nFlamelets, 0.0);

    forAll(fuelMass, kk)
    {
        fuelMass[kk] = fvc::domainIntegrate(Fi[kk]*rho).value();
    }

    forAll(activeFlamelets, kk)
    {
        activeFlamelets[kk] = flamelets[kk]().isActive(Fi[kk]);
    }

    forAll(activeFlamelets, kk)
    {
        reduce(activeFlamelets[kk], orOp<bool>());
    }

    for(label nf = 0; nf < nFlamelets; nf++)
    {
        flamelets[nf]().updateMixingFieldDistribution(curChi, GREAT);
        flamelets[nf]().evolveRegion();
    }
