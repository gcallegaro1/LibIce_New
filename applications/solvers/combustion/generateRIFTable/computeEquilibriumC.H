
forAll(zInterval, zi)
{

    Z = zInterval[zi];
    Z.correctBoundaryConditions();

    scalar maxZ2 = zInterval[zi]*(1.0 - zInterval[zi]);

    forAll(z2Interval, z2i)
    {

        Z2 = z2Interval[z2i]*maxZ2;
        Z2.correctBoundaryConditions();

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

                    Info << "Computing c0 for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;

                    flamelets[nf]().updateChemicalCompositionVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDF[zi][z2i],
                        betaPDF[zi][z2i],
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

                    Info << "Computing c0 for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;

                    flamelets[nf]().updateChemicalCompositionParallelVirtualFuel
                    (
                        Z,
                        Z2,
                        alphaPDF[zi][z2i],
                        betaPDF[zi][z2i],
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

/*
        forAll(pvSpeciesInOutput, pvoi)
        {
            c += Youtput[pvSpeciesInOutput[pvoi]] * progressVariableCoeffs[pvoi];
        }
*/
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

            Info << "computing equilibrium c" << endl;

            equilibriumC[zi][z2i] = c[0];

            Info << "Equilibrium c for z = " << zInterval[zi] << ", z2 = " << z2Interval[z2i] << ", = " << equilibriumC[zi][z2i] << endl;

            Info << "computing virtualYAtEquilibrium" << endl;

//            forAll(virtualYAtEquilibrium, vi)
            {
                virtualYAtEquilibrium[virtualIndexing::fuel][zi][z2i] = Y[fuelIndex][0];
                virtualYAtEquilibrium[virtualIndexing::CO][zi][z2i] = Y[coIndex][0];
                virtualYAtEquilibrium[virtualIndexing::CO2][zi][z2i] = Y[co2Index][0];
                virtualYAtEquilibrium[virtualIndexing::H2O][zi][z2i] = Y[h2oIndex][0];
                virtualYAtEquilibrium[virtualIndexing::H2][zi][z2i] = Y[h2Index][0];
                virtualYAtEquilibrium[virtualIndexing::N2][zi][z2i] = Y[n2Index][0];
                virtualYAtEquilibrium[virtualIndexing::O2][zi][z2i] = Y[o2Index][0];

                Info << "Equilibrium CO2 for z = " << zInterval[zi] << ", z2 = " << z2Interval[z2i] << ", = " << virtualYAtEquilibrium[virtualIndexing::CO2][zi][z2i] << endl;
                Info << "Equilibrium CO for z = " << zInterval[zi] << ", z2 = " << z2Interval[z2i] << ", = " << virtualYAtEquilibrium[virtualIndexing::CO][zi][z2i] << endl;
                Info << "Equilibrium O2 for z = " << zInterval[zi] << ", z2 = " << z2Interval[z2i] << ", = " << virtualYAtEquilibrium[virtualIndexing::O2][zi][z2i] << endl;

            }

            Info << "computing Youtput" << endl;

            forAll(Youtput, oi)
            {
                YOutputAtEquilibrium[oi][zi][z2i] = Youtput[oi][0];
                Info << "Equilibrium " << Youtput[oi].name() << " for z = " << zInterval[zi] << ", z2 = " << z2Interval[z2i] << ", = " << YOutputAtEquilibrium[oi][zi][z2i] << endl;
            }

            Info << "computed equilibrium values" << endl;

        }

    }
}


//timeIndex++;
