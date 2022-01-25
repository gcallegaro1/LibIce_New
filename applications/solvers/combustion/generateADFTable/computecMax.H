
forAll(zInterval, zi)
{

    Z = zInterval[zi];
    Z.correctBoundaryConditions();

    scalar maxZ2 = zInterval[zi]*(1.0 - zInterval[zi]);

    forAll(z2Interval, z2i)
    {

        Z2 = z2Interval[z2i]*maxZ2;
        Z2.correctBoundaryConditions();

        if(noVarianceAtEquilibrium)
        {
            Z2 = 0.0;
            Z2.correctBoundaryConditions();
        }

        volScalarField alphaPDFEq = alphaPDF[zi][z2i];
        volScalarField betaPDFEq = betaPDF[zi][z2i];

        if(noVarianceAtEquilibrium)
        {
            updateAlphaAndBeta(alphaPDFEq, betaPDFEq, Z, Z2);
        }

        //updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);

        PtrList<volScalarField> Ytemp(Y.size());
        forAll(Ytemp, ns)
        {
            Ytemp.set
            (
                ns,
                new volScalarField(Y[ns])
            );
            forAll(Ytemp[ns], celli)
            {
                Ytemp[ns][celli] = 0.0;
            }
            Ytemp[ns].correctBoundaryConditions();
            Y[ns] = Ytemp[ns];
        }

        volScalarField sootTemp = sootCFD;
        volScalarField nsootTemp = nsootCFD;
        volScalarField fvTemp = fvCFD;

        forAll(sootCFD, celli)
        {
            sootCFD[celli] = 0.0;
            nsootCFD[celli] = 0.0;
            fvCFD[celli] = 0.0;
        }
        sootCFD.correctBoundaryConditions();
        nsootCFD.correctBoundaryConditions();
        fvCFD.correctBoundaryConditions();

        PtrList<volScalarField> YtempOutput(Youtput.size());
        forAll(YtempOutput, ns)
        {
            YtempOutput.set
            (
                ns,
                new volScalarField(Youtput[ns])
            );
            
            forAll(YtempOutput[ns], celli)
            {
                YtempOutput[ns][celli] = 0.0;
            }            
            YtempOutput[ns].correctBoundaryConditions();
            Youtput[ns] = YtempOutput[ns];
        }

        forAll(c, celli)
        {
            c[celli] = 0.0;
        } 
        c.correctBoundaryConditions();

        for(label nf = 0; nf < nFlamelets; nf++)
        {

            if
            (
                nf == 0
                ||
                (nf > 0 && activeFlamelets[nf]))
            {

                if(!Pstream::parRun())
                {

                    //Info << "Computing cMax for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i];

                    flamelets[nf]().updateChemicalCompositionVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDFEq,
                        betaPDFEq,
                        Ytemp,
                        YtempOutput,
                        sdr[nf]().ChiSt(),
                        sootTemp,
                        nsootTemp,
                        fvTemp,
                        outputSpecies,
                        fuelName,
                        cFuel,
                        hFuel,
                        oFuel,
                        nFuel,
                        stoichiometricMixtureFraction
                    );
                }
                else
                {

                    //Info << "Computing cMax for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i];

                    flamelets[nf]().updateChemicalCompositionParallelVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDFEq,
                        betaPDFEq,
                        Ytemp,
                        YtempOutput,
                        sdr[nf]().ChiSt(),
                        sootTemp,
                        nsootTemp,
                        fvTemp,
                        outputSpecies,
                        fuelName,
                        cFuel,
                        hFuel,
                        oFuel,
                        nFuel,
                        stoichiometricMixtureFraction
                    );
                }

                forAll(Y, ns)
                {
                    Y[ns] += If[nf] * Ytemp[ns];
                }

                forAll(Youtput, no)
                {
                    Youtput[no] += If[nf] * YtempOutput[no];
                }

                sootTemp.correctBoundaryConditions();
                sootCFD += If[nf] * sootTemp;
                sootCFD.correctBoundaryConditions();

                nsootTemp.correctBoundaryConditions();
                    nsootCFD += If[nf] * nsootTemp;
                nsootCFD.correctBoundaryConditions();

                fvTemp.correctBoundaryConditions();
                fvCFD += If[nf] * fvTemp;
                fvCFD.correctBoundaryConditions();

            }

        }

        if(whatToTabulate == "h298")
        {

            gasHThermoPhysics realMixture = 0.0 * Y[0][0] *  gasProperties[0];

            forAll(Y, ns)
            {
               realMixture += Y[ns][0] *  gasProperties[ns];
            }

            c = -realMixture.Hf();
        }
        else
        {
            FatalErrorIn(args.executable()) << " RIF table only supports h298 for tabulation" << endl;
        }

        c.correctBoundaryConditions();

        if(Pstream::master() || !Pstream::parRun())
        {
        //    cMax[zi][z2i] = c[0]-c0[zi][z2i];
            cMax[zi][z2i] = c[0];
        }
        //Info << ", cMax = " << cMax[zi][z2i] << endl;

    }
}
