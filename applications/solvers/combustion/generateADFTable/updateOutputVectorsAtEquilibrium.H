{
    forAll(outputData, odi)
    {
        forAll(outputData[odi], zi)
        {
            forAll(outputData[odi][zi], z2i)
            {
                outputData[odi][zi][z2i].setSize(timeIndex+1);
            }
        }
    }
}
/*
{
    forAll(outputNOxData, odi)
    {
        forAll(outputNOxData[odi], zi)
        {
            forAll(outputNOxData[odi][zi], z2i)
            {
                outputNOxData[odi][zi][z2i].setSize(timeIndex+1);
            }
        }
    }
}*/

curFileIndex = 0;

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
                (nf > 0 && activeFlamelets[nf])
            )
            {

                if(!Pstream::parRun())
                {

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


        Info << "updating composition at equilibrium with"
                << " Chi = " << ChiInterval[ic] << "\t"
                << "; Z = " << Z[0] << "\t"
                << "; Z2 = " << Z2[0] << "\t"
                << "; c = " << c[0] << "\t"
                << "; c - c0 = " << c[0] - c0[zi][z2i] << "\t"
                << "; cMax = " << cMax[zi][z2i] << "\t"
                << "; c0 = " << c0[zi][z2i] << "\t"
                << "; CO2 = " << Y[co2Index][0] << "\t"
                << "; fuel = " << Y[fuelIndex][0] << "\t"
                << "; O2 = " << Y[o2Index][0] << "\t"
                << "; N2 = " << Y[n2Index][0] << "\t"
                << endl;


        if(Pstream::master() || !Pstream::parRun())
        {

            outputData[PSRtableTimeOrder::time][zi][z2i][timeIndex] = GREAT;
            outputData[PSRtableTimeOrder::p][zi][z2i][timeIndex] = thermo.p()[0];
            outputData[PSRtableTimeOrder::T][zi][z2i][timeIndex] = thermo.T()[0];
            outputData[PSRtableTimeOrder::Z][zi][z2i][timeIndex] = Z[0];
            outputData[PSRtableTimeOrder::c][zi][z2i][timeIndex] = c[0] - c0[zi][z2i];
            outputData[PSRtableTimeOrder::cDot][zi][z2i][timeIndex] = 0;

            outputData[PSRtableTimeOrder::fuel][zi][z2i][timeIndex] = Y[fuelIndex][0];
            outputData[PSRtableTimeOrder::CO2][zi][z2i][timeIndex] = Y[co2Index][0];
            outputData[PSRtableTimeOrder::H2O][zi][z2i][timeIndex] = Y[h2oIndex][0];
            outputData[PSRtableTimeOrder::O2][zi][z2i][timeIndex] = Y[o2Index][0];
            outputData[PSRtableTimeOrder::N2][zi][z2i][timeIndex] = Y[n2Index][0];
            outputData[PSRtableTimeOrder::CO][zi][z2i][timeIndex] = Y[coIndex][0];
            outputData[PSRtableTimeOrder::H2][zi][z2i][timeIndex] = Y[h2Index][0];

            forAll(outputSpeciesNames, kk)
            {
                outputData[PSRtableTimeOrder::END_ + kk][zi][z2i][timeIndex] = Youtput[kk][0];
            }

            outputData[outputData.size()-1][zi][z2i][timeIndex] = 0;

//             if(computeNOx)
//             {
//                 outputNOxData[NOxOrder::noxTime][zi][z2i][timeIndex] =  outputNOxData[NOxOrder::noxTime][zi][z2i][timeIndex-1];
//                 outputNOxData[NOxOrder::maxNOx][zi][z2i][timeIndex] = outputNOxData[NOxOrder::maxNOx][zi][z2i][timeIndex-1];
//                 outputNOxData[NOxOrder::pvNOx][zi][z2i][timeIndex] = outputNOxData[NOxOrder::pvNOx][zi][z2i][timeIndex-1];
//             }

            curFileIndex++;

        }
    }
}


timeIndex++;
