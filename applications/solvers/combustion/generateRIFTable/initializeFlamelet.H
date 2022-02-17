    for(label nf = 0; nf < nFlamelets; nf++)
    {

        // initializing flamelet fields at startTime

        wordList speciesInAir(4);

        speciesInAir[0] = "O2";
        speciesInAir[1] = "CO2";
        speciesInAir[2] = "N2";
        speciesInAir[3] = "H2O";

        const PtrList<volScalarField>& YRIF(flamelets[nf]().Y());

        scalarField compositionInAir(flamelets[nf]().Y().size(), 0);

        scalarField avgCompositionsInAir(speciesInAir.size());

        label fuelIndexRIF = -1;
        label o2IndexRIF = -1;

        label fuelIndexCFD = -1;
        label o2IndexCFD = -1;

        label o2InAirIndex = -1;
        label fuelIndexInAir = -1;

        scalar avgP = p.weightedAverage(mesh.V()).value();

        labelList airLabelsCFD(speciesInAir.size(), -1);
        labelList airLabelsRIF(speciesInAir.size(), -1);

        forAll(speciesInAir, i)
        {

            forAll(YRIF, j)
            {

                if(speciesInAir[i] == YRIF[j].name())
                {
                    airLabelsRIF[i] = j;
                }

                if(YRIF[j].name() == fuelName)
                {
                    fuelIndexRIF = j;
                }

                if(YRIF[j].name() == "O2")
                {
                    o2IndexRIF = j;
                }

            }

            if(speciesInAir[i] == "O2")
            {
                o2InAirIndex = i;
            }

            if(speciesInAir[i] == fuelName)
            {
                fuelIndexInAir = i;
            }

        }

        forAll(speciesInAir, i)
        {
            forAll(Y, j)
            {

                if(speciesInAir[i] == Y[j].name())
                {
                    airLabelsCFD[i] = j;
                }

                if(Y[j].name() == fuelName)
                {
                    fuelIndexCFD = j;
                }

                if(Y[j].name() == "O2")
                {
                    o2IndexCFD = j;
                }

            }
        }

        forAll(Y, i)
        {
            forAll(speciesInAir, j)
            {

                if(Y[i].name() == speciesInAir[j])
                {
                    avgCompositionsInAir[j] = fvc::domainIntegrate(rho * Y[i]).value()/fvc::domainIntegrate(rho).value();
                }

            }
        }

        scalar fuelStoich = 1.0;
        scalar o2Stoich = stoichiometricMassAirFuelRatio / (1.0 + .766/.233);

        scalarField otherSpeciesInAir(speciesInAir.size());

        forAll(otherSpeciesInAir, j)
        {
            if(j != o2InAirIndex)
            {
                otherSpeciesInAir[j] = avgCompositionsInAir[j]/avgCompositionsInAir[o2InAirIndex]*o2Stoich;
            }
        }

        otherSpeciesInAir[o2InAirIndex] = o2Stoich;

        scalar stoichMixtureFraction = fuelStoich / (1.0 + sum(otherSpeciesInAir));

        if(fuelIndexInAir > -1)
        {
            Info << "Premixed fuel found" << endl;
            stoichMixtureFraction =  fuelStoich / (1.0 + sum(otherSpeciesInAir) - otherSpeciesInAir[fuelIndexInAir]);
        }

        forAll(airLabelsRIF, j)
        {
            label airIndex = airLabelsRIF[j];
            compositionInAir[airIndex] = avgCompositionsInAir[j];
        }

        scalar avgEnthalpy = fvc::domainIntegrate(rho * (hs)).value()/fvc::domainIntegrate(rho).value();

        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(airLabelsCFD, i)
        {
            label airIndex = airLabelsCFD[i];
            mixture += avgCompositionsInAir[i] * gasProperties[airIndex];
        }

        scalar airT = mixture.THs(avgEnthalpy, avgP, 500.0);

        Info << "Boundary conditions" << endl;
        Info << "{" << endl;

        Info << "\n    Z = " << 0 << ";\n" <<  endl;
        Info << "    T = " << airT << ";" << endl;

        label kk = 0;

        forAll(speciesInAir, i)
        {
            Info << "    " << speciesInAir[i] << " = " << avgCompositionsInAir[i] << ";" << endl;
        }
        Info << "}" << endl;


        Info << "{" << endl;
        Info << "\n    Z = 1;\n\n    T = " << Tfuel << ";" << endl;
        Info << "}" << endl;

        Info << "Fuel index RIF = " << fuelIndexRIF << ", fuel index CFD = " << fuelIndexCFD << endl;

//        Info << "air composition = " << compositionInAir << endl;

        scalar Tf = Tfuel;

        if(!freezeFuelTemperature)
        {
            Tf = T0;
        }

        flamelets[nf]().initialize
        (
            compositionInAir,
            fuelIndexRIF,
            airT,
            Tf,
            0.0
        );

        Info << "Stoichiometric mixture fraction is " << stoichMixtureFraction << endl;

        combustionProperties.remove("stoichiometricMixtureFraction");
        combustionProperties.add("stoichiometricMixtureFraction", stoichMixtureFraction);
    }

