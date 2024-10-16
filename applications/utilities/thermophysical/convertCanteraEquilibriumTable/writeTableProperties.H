    {

        fileName tablePath(args.path());

        IOdictionary tableProperties
        (
            IOobject
            (
                "tableProperties",
                runTime.constant(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE,
                false

            )
        );

        tableProperties.add("assumeMixingLine", assumeMixingLine);
        tableProperties.add("rhoInPvSource", "false");
        tableProperties.add("includeFuelEvaporation", includeFuelEvaporation);
        tableProperties.add("TFuelMixingLine", TFuelMixingLine);
        tableProperties.add("cValues", cInterval);
        tableProperties.add("c2Values", c2Interval);
        tableProperties.add("z2Values", z2Interval);
        tableProperties.add("zValues", zInterval);
        tableProperties.add("tValues", tInterval);
        tableProperties.add("pValues", pInterval);
        tableProperties.add("species", speciesNames);
        tableProperties.add("stoichiometricMixtureFraction", stoichiometricMixtureFraction);
        tableProperties.add("speciesW", speciesW);

        OFstream dataStream(tablePath/"tableProperties");
        Info << "dataStream = " << dataStream << endl;
        tableProperties.writeData(dataStream);


    }

    forAll(tableData, i)
    {
        tableData[i].write();
    }

